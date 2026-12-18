/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Rene Schmieding
*
* Contact: Martin J. Kuehn <Martin.Kuehn@DLR.de>
*
* Licensed under the Apache License, Version 2.0 (the "License");
* you may not use this file except in compliance with the License.
* You may obtain a copy of the License at
*
*     http://www.apache.org/licenses/LICENSE-2.0
*
* Unless required by applicable law or agreed to in writing, software
* distributed under the License is distributed on an "AS IS" BASIS,
* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
* See the License for the specific language governing permissions and
* limitations under the License.
*/
#ifndef MIO_IO_CSV_SERIALIZER_H
#define MIO_IO_CSV_SERIALIZER_H

#include "memilio/io/io.h"
#include "memilio/io/serializer_base.h"
#include "memilio/utils/compiler_diagnostics.h"
#include "memilio/utils/logging.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <ios>
#include <iterator>
#include <list>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mio
{

enum CsvIOFlag
{
    IOF_CSV_NoHeader      = 1 << 10,
    IOF_CSV_NoContext     = 1 << 11,
    IOF_CSV_TrailingComma = 1 << 12,
    IOF_CSV_ScanOnly      = 1 << 13,
};

// namespace for fixed special values
namespace CsvGlyph
{

static constexpr std::string_view line_feed     = "\r\n"; // use CRLF, independent of platorm
static constexpr std::string::value_type comma  = ','; // a simple comma, no spaces
static constexpr std::string::value_type quote  = '"';
static constexpr std::string_view escape_list   = ",\"\r\n"; // characters to escape
static constexpr std::string use_parent_context = {static_cast<char>(21)}; // indicates that the context did not change
// Note: char 21 is a non-alphanumeric character (NAK), so it should never be used in a type name
static constexpr StatusCode scan_only_code = StatusCode(-1);

} // namespace CsvGlyph

// handling both input and output would require handling several special cases (lists, optionals) and annoying
// workarounds (istream vs. ostream). using a virtual class allows specializing for a single purpose
class CsvStreamBase
{
public:
    struct List {
    };
    struct Optional {
    };

    CsvStreamBase(int flags, char context_delim)
        : m_delim(context_delim)
        , m_flags(flags)
    {
    }

    CsvStreamBase(CsvStreamBase&)             = delete;
    CsvStreamBase(CsvStreamBase&&)            = delete;
    CsvStreamBase& operator=(CsvStreamBase&)  = delete;
    CsvStreamBase& operator=(CsvStreamBase&&) = delete;
    virtual ~CsvStreamBase()                  = default;

    void write(const std::string& type, std::string value)
    {
        // write header if needed
        if (!has_flag(IOF_CSV_NoHeader)) {
            if (has_flag(IOF_CSV_NoContext)) {
                m_header.emplace_back(type); // TODO: check for duplicates and log warn/error or fail?
            }
            else {
                m_header.emplace_back(full_context(type));
            }
        }
        // store formatted value
        m_row.emplace_back(std::move(value));
    }

    // not pure virtual, as undefined for writers
    virtual IOResult<std::string> read(const std::string& type)
    {
        mio::unused(type);
        assert(false);
        return failure(StatusCode::UnknownError);
    }

    bool is_top_level() const
    {
        return m_level == 0;
    }

    std::string current_context() const
    {
        if (m_context.empty()) {
            return {};
        }
        return m_context.back();
    }

    std::string full_context() const
    {
        if (m_context.empty()) {
            return {};
        }
        auto itr            = m_context.begin();
        std::string context = *itr++;
        for (; itr != m_context.end(); ++itr) {
            context += m_delim + *itr;
        }
        return context;
    }

    std::string full_context(std::string type) const
    {
        if (type == CsvGlyph::use_parent_context) {
            return full_context();
        }
        return m_context.empty() ? type : full_context() + m_delim + type;
    }

    void disable_header()
    {
        m_flags |= IOF_CSV_NoHeader;
        m_header.clear();
    }

    void push_context(std::string type)
    {
        assert((!type.empty() || has_flag(IOF_CSV_NoHeader)) && "Malformed serialize call");

        if (!skip_context(type)) {
            m_context.emplace_back(std::move(type));
        }
        ++m_level;
    }

    void pop_context(const std::string& type)
    {
        assert(m_level > 0); // should never fail

        --m_level;
        if (!skip_context(type)) {
            assert(type == m_context.back());
            m_context.pop_back();
        }
        // when reaching top level (again), finalize row
        if (is_top_level()) {
            finalize_row();
        }
    }

    // rfc 4180 compliant
    static void write_csv_value(std::ostream& out, std::string_view str)
    {
        size_t head = str.find_first_of(CsvGlyph::escape_list);
        if (head == std::string::npos) {
            out << std::move(str);
            return;
        }
        size_t tail = 0;
        head        = str.find(CsvGlyph::quote, head); // check if head is a ", or find next
        out << CsvGlyph::quote;
        while (head != std::string::npos) {
            out << str.substr(tail, head - tail) << CsvGlyph::quote;
            tail = head;
            head = str.find(CsvGlyph::quote, head + 1); // find next "
        }
        out << str.substr(tail) << CsvGlyph::quote;
    }

    IOResult<void> read_csv_row(std::istream& in)
    {
        std::string line_string;
        std::getline(in, line_string);
        if (!in) {
            return failure(StatusCode::EndOfFile, "Reached end of Table");
        }
        if (line_string.back() == CsvGlyph::line_feed.front()) {
            line_string.pop_back();
        }

        size_t tail = 0; // position in line at start of (a subsection of) value
        size_t head = std::string::npos; // search head looking for commas or quotes
        std::string value;
        std::string_view line(line_string);
        while (tail < line.size()) {
            if (line[tail] != CsvGlyph::quote) { // read non-quoted value
                head = line.find(CsvGlyph::comma, tail + 1);
                value.append(line.substr(tail, head - tail));
                if (head != std::string::npos) {
                    tail = head + 1;
                }
                else {
                    tail = head;
                }
            }
            else { // read quoted value, handling escaped quotes and multi-line values
                head = line.find(CsvGlyph::quote, tail + 1);
                // search for the final quote, while handling escaped quotes and newlines
                while ((head + 1 < line.size() && line[head + 1] == CsvGlyph::quote) || head == std::string::npos) {
                    if (head != std::string::npos) {
                        value.append(line.substr(tail + 1, head - tail));
                        tail = head + 1;
                        head = line.find(CsvGlyph::quote, tail + 1);
                    }
                    else {
                        value.append(line.substr(tail + 1)).append(1, '\n');
                        line_string.clear();
                        if (!std::getline(in, line_string)) {
                            return failure(StatusCode::InvalidValue,
                                           "Unexpected read error while looking for double quote.");
                        }
                        if (line_string.back() == CsvGlyph::line_feed.front()) {
                            line_string.pop_back();
                        }
                        line = std::string_view(line_string);
                        tail = -1; // usually we skip an escaped char (via tail + 1), but here we already skipped \n
                        head = line.find(CsvGlyph::quote, 0);
                    }
                }
                if (head == line.size() - 1 || (head + 1 < line.size() && line[head + 1] == CsvGlyph::comma)) {
                    value.append(line.substr(tail + 1, head - tail - 1)); // drop trailing quote
                    tail = head + 2; // skip comma; ends while if larger than line.size (also, head + 2 <= npos)
                }
                else {
                    return failure(StatusCode::InvalidValue, "Encountered non-standard formatting (see RFC 4180).");
                }
            }
            m_row.emplace_back();
            std::swap(value, m_row.back());
        }
        return success();
    }

    bool has_flag(CsvIOFlag flag) const
    {
        return m_flags & flag;
    }

protected:
    virtual void finalize_row() = 0;

    std::list<std::string> m_context;
    std::vector<std::string> m_row;
    std::vector<std::string> m_header;

private:
    bool skip_context(const std::string& type) const
    {
        return is_top_level() || (type == CsvGlyph::use_parent_context);
    }

    char m_delim;
    int m_flags;
    size_t m_level = 0;
};

class CsvStreamWriter : public CsvStreamBase
{
public:
    CsvStreamWriter(std::ostream& out, int flags, char context_delim = ':')
        : CsvStreamBase(flags, context_delim)
        , m_stream(out)
    {
    }

protected:
    void finalize_row() override
    {
        assert(m_row.size() > 0);
        assert(m_header.size() > 0 || has_flag(IOF_CSV_NoHeader));
        if (!has_flag(IOF_CSV_NoHeader)) {
            auto header_itr = m_header.begin();
            m_stream << *header_itr++;
            for (; header_itr != m_header.end(); ++header_itr) {
                m_stream << CsvGlyph::comma << *header_itr;
            }
            if (has_flag(IOF_CSV_TrailingComma)) {
                m_stream << CsvGlyph::comma;
            }
            m_stream << CsvGlyph::line_feed;
            disable_header();
        }
        auto row_itr = m_row.begin();
        write_csv_value(m_stream, *row_itr);
        row_itr++;
        for (; row_itr != m_row.end(); ++row_itr) {
            m_stream << CsvGlyph::comma;
            write_csv_value(m_stream, *row_itr);
        }
        if (has_flag(IOF_CSV_TrailingComma)) {
            m_stream << CsvGlyph::comma;
        }
        m_stream << CsvGlyph::line_feed;
        m_row.clear();
    }

private:
    std::ostream& m_stream;
};

class CsvStreamStringWriter : public CsvStreamBase
{
public:
    CsvStreamStringWriter(int flags, char context_delim = ':')
        : CsvStreamBase(flags, context_delim)
    {
        disable_header();
    }

    std::string string() &&
    {
        return std::move(m_stream).str();
    }

protected:
    void finalize_row() override
    {
        auto row_itr = m_row.begin();
        write_csv_value(m_stream, *row_itr);
        row_itr++;
        for (; row_itr != m_row.end(); ++row_itr) {
            m_stream << CsvGlyph::comma;
            write_csv_value(m_stream, *row_itr);
        }
        m_row.clear();
    }

private:
    std::ostringstream m_stream;
};

class CsvHeaderScanner : public CsvStreamBase
{
public:
    CsvHeaderScanner(int flags, char context_delim)
        : CsvStreamBase(flags | IOF_CSV_ScanOnly, context_delim)
    {
    }

    IOResult<std::string> read(const std::string& type) override
    {
        if (has_flag(IOF_CSV_NoContext)) {
            m_header.emplace_back(type); // TODO: check for duplicates and log warn/error or fail?
        }
        else {
            m_header.emplace_back(full_context(type));
        }
        return success();
    }

    std::vector<std::string>&& get_header() &&
    {
        assert(has_flag(IOF_CSV_ScanOnly));
        return std::move(m_header);
    }

protected:
    void finalize_row() override
    {
        m_row.clear();
    }
};

class CsvStreamReader : public CsvStreamBase
{
public:
    CsvStreamReader(std::istream& in, std::vector<std::string> header, int flags, char context_delim = ':')
        : CsvStreamBase(flags, context_delim)
        , m_stream(in)
    {
        assert(header.size() < tombstone);
        m_header.swap(header);
    }

    IOResult<std::string> read(const std::string& type) override
    {
        mio::unused(type);
        if (m_row.empty()) {
            BOOST_OUTCOME_TRY(read_csv_row(m_stream));
            m_row_position = 0;
        }
        if (m_first_read) {
            BOOST_OUTCOME_TRY(map_header());
            m_first_read = false;
        }
        if (!m_type_map.empty()) {
            std::string lookup_type = has_flag(IOF_CSV_NoContext) ? type : full_context(type);
            auto itr                = m_type_map.find(lookup_type);
            if (itr == m_type_map.end() || itr->second == tombstone) {
                return failure(StatusCode::KeyNotFound, lookup_type);
            }
            return success(m_row[itr->second]);
        }
        if (m_row_position >= m_row.size()) {
            return failure(StatusCode::InvalidFileFormat, "Expected value for " + full_context(type));
        }
        return success(m_row[m_row_position++]);
    }

protected:
    void finalize_row() override
    {
        m_row.clear();
    }

private:
    IOResult<void> map_header()
    {
        if (!has_flag(IOF_CSV_NoHeader)) {
            for (auto&& type : m_header) {
                auto [_, new_entry] = m_type_map.insert({type, tombstone});
                if (!new_entry) {
                    return failure(
                        StatusCode::InvalidFileFormat,
                        "Header has duplicate keys, and cannot be used. Export without setting IOF_CSV_NoContext."
                        " If the values appear in the default order, try skipping the header.");
                }
            }
            m_header.clear();
            size_t i = 0;
            for (auto& type : m_row) {
                auto [_, new_entry] = m_type_map.insert_or_assign(type, i++);
                if (new_entry) {
                    mio::log_info("Unknown key {}. Assuming first row contains values.", type);
                    m_type_map.clear();
                    return success();
                }
            }
            if (i != m_type_map.size()) {
                return failure(StatusCode::InvalidFileFormat, "Missing keys in header.");
            }
        }
        m_row.clear();
        BOOST_OUTCOME_TRY(read_csv_row(m_stream));
        return success();
    }

    std::unordered_map<std::string, size_t> m_type_map;
    bool m_first_read                 = true;
    static constexpr size_t tombstone = -1;
    size_t m_row_position{};
    std::istream& m_stream;
};

class CsvStreamStringReader : public CsvStreamBase
{
public:
    CsvStreamStringReader(std::string input, int flags, char context_delim = ':')
        : CsvStreamBase(flags, context_delim)
        , m_stream(std::move(input))
    {
        disable_header();
    }

    IOResult<std::string> read(const std::string& type) override
    {
        mio::unused(type);
        if (m_row.empty()) {
            auto result = read_csv_row(m_stream);
            if (!result) {
                return failure(result.error());
            }
            m_row_position = 0;
        }
        if (m_row_position >= m_row.size()) {
            return failure(StatusCode::InvalidFileFormat, "While reading " + full_context(type));
        }
        return success(m_row[m_row_position++]);
    }

protected:
    void finalize_row() override
    {
        m_row.clear();
    }

private:
    size_t m_row_position{};
    std::istringstream m_stream;
};

template <class T>
concept IsTriviallyCsvWritable = std::is_scalar_v<T> || std::is_convertible_v<T, std::string>;

class CsvSerializerObject : public SerializerBase
{
public:
    CsvSerializerObject(std::shared_ptr<CsvStreamBase> stream, std::string type, std::shared_ptr<IOStatus> status,
                        int flags)
        : SerializerBase(status, flags)
        , m_stream(std::move(stream))
        , m_type(std::move(type))
    {
        assert(m_stream != nullptr);
        assert(m_status != nullptr);
        m_stream->push_context(m_type);
    }

    CsvSerializerObject()                                      = delete;
    CsvSerializerObject(CsvSerializerObject&&)                 = delete;
    CsvSerializerObject(const CsvSerializerObject&)            = delete;
    CsvSerializerObject& operator=(CsvSerializerObject&&)      = delete;
    CsvSerializerObject& operator=(const CsvSerializerObject&) = delete;

    ~CsvSerializerObject()
    {
        if (status().is_ok() || status().code() == CsvGlyph::scan_only_code) {
            m_stream->pop_context(m_type);
        }
    }

    template <IsTriviallyCsvWritable T>
    IOResult<std::string> convert_to_string(const T& value) const
    {
        if constexpr (std::is_convertible_v<T, std::string>) {
            return value;
        }
        else {
            std::stringstream sstream;
            if constexpr (std::is_enum_v<T>) {
                const auto underlying = std::underlying_type_t<T>(value);
                sstream << underlying;
            }
            else {
                sstream << value;
            }
            if (!sstream) {
                return failure(StatusCode::InvalidValue,
                               "Failed to parse value for " + m_stream->full_context(m_type) + " into string.");
            }
            return std::move(sstream).str();
        }
    }

    template <IsTriviallyCsvWritable T>
    IOResult<void> convert_from_string(std::string s, T& value) const
    {
        if constexpr (std::is_convertible_v<T, std::string>) {
            value = s;
        }
        else {
            std::stringstream sstream(std::move(s));
            if constexpr (std::is_enum_v<T>) {
                std::underlying_type_t<T> underlying{};
                sstream >> underlying;
                value = static_cast<T>(underlying);
            }
            else {
                sstream >> value;
            }
            if (!sstream) {
                return failure(StatusCode::InvalidValue, "Failed to parse \"" + sstream.str() + "\" into a value for " +
                                                             m_stream->full_context(m_type) + ".");
            }
        }
        return success();
    }

    template <IsTriviallyCsvWritable T>
    void add_element(const std::string& type, const T& value)
    {
        if (status().is_ok()) {
            if (auto result = capture_status(convert_to_string(value))) {
                m_stream->write(type, result.value());
            }
        }
    }

    template <class T>
        requires(!IsTriviallyCsvWritable<T>)
    void add_element(const std::string& type, const T& value);

    template <class Iter>
    void add_list(const std::string& type, Iter a, Iter b);

    template <class T>
    void add_optional(const std::string& type, const T* value);

    template <IsTriviallyCsvWritable T>
    IOResult<T> expect_element(const std::string& type, Tag<T> tag)
    {
        mio::unused(tag);
        if (m_stream->has_flag(IOF_CSV_ScanOnly)) {
            mio::unused(m_stream->read(type));
            return failure(CsvGlyph::scan_only_code);
        }
        if (status().is_error()) {
            return failure(*m_status);
        }
        BOOST_OUTCOME_TRY(auto&& read_result, capture_status(m_stream->read(type)));
        T t;
        BOOST_OUTCOME_TRY(capture_status(convert_from_string(read_result, t)));
        return success(t);
    }

    template <class T>
        requires(!IsTriviallyCsvWritable<T>)
    IOResult<T> expect_element(const std::string& type, Tag<T> tag);

    template <class T>
    IOResult<boost::optional<T>> expect_optional(const std::string& type, Tag<T> tag);

    template <class T>
    IOResult<std::vector<T>> expect_list(const std::string& type, Tag<T> tag);

private:
    // passes a result through, setting status to its error if available
    template <class T>
    IOResult<T>&& capture_status(IOResult<T>&& result)
    {
        if (result.has_error()) {
            *m_status = result.error();
        }
        return std::move(result);
    }

    std::shared_ptr<CsvStreamBase> m_stream;
    std::string m_type;
};

class CsvSerializerContext : public SerializerBase
{
public:
    CsvSerializerContext(std::shared_ptr<CsvStreamBase> stream, std::shared_ptr<IOStatus> status, int flags)
        : SerializerBase{status, flags}
        , m_stream(std::move(stream))
    {
        assert(m_stream != nullptr);
        assert(m_status != nullptr);
    }

    CsvSerializerObject create_object(std::string type)
    {
        return {m_stream, std::move(type), m_status, m_flags};
    }

    CsvSerializerObject expect_object(std::string type)
    {
        return {m_stream, std::move(type), m_status, m_flags};
    }

    template <IsTriviallyCsvWritable T>
    friend void serialize_internal(CsvSerializerContext& ctxt, const T& t)
    {
        if (ctxt.m_stream->is_top_level()) { // trivial types (like int) are given no name, so we cannot add a header
            ctxt.m_stream->disable_header();
        }
        ctxt.create_object(CsvGlyph::use_parent_context).add_element(ctxt.m_stream->current_context(), t);
    }

    template <IsContainer T>
    friend void serialize_internal(CsvSerializerContext& ctxt, const T& t)
    {
        if (ctxt.m_stream->is_top_level()) { // seperate a top level list into the rows of the csv file
            for (auto& row_object : t) {
                serialize(ctxt, row_object);
            }
        }
        else {
            ctxt.create_object(CsvGlyph::use_parent_context)
                .add_list(ctxt.m_stream->current_context(), t.begin(), t.end());
        }
    }

    template <IsTriviallyCsvWritable T>
    friend IOResult<T> deserialize_internal(CsvSerializerContext& ctxt, Tag<T> tag)
    {
        if (ctxt.m_stream->is_top_level()) { // trivial types (like int) are given no name, so we cannot add a header
            ctxt.m_stream->disable_header();
        }
        return ctxt.expect_object(CsvGlyph::use_parent_context).expect_element(ctxt.m_stream->current_context(), tag);
    }

    template <IsContainer T>
    friend IOResult<T> deserialize_internal(CsvSerializerContext& ctxt, Tag<T> tag)
    {
        using RowT = std::decay_t<decltype(*(std::declval<T>().begin()))>;
        mio::unused(tag);
        if (!ctxt.m_stream->is_top_level()) {
            return ctxt.expect_object(CsvGlyph::use_parent_context)
                .expect_list(ctxt.m_stream->current_context(), Tag<RowT>{});
        }
        // gather rows into one list item each. since we cannot know how many there are, we continue until EOF
        T t;
        while (ctxt.status().is_ok()) {
            auto row_result = deserialize(ctxt, Tag<RowT>{});
            if (!row_result) {
                if (row_result.error().code() == StatusCode::EndOfFile) {
                    return success(t);
                }
                return failure(row_result.error());
            }
            t.insert(t.end(), row_result.value());
        }
        return failure(ctxt.status());
    }

private:
    std::shared_ptr<CsvStreamBase> m_stream;
};

template <class T>
    requires(!IsTriviallyCsvWritable<T>)
void CsvSerializerObject::add_element(const std::string& type, const T& value)
{
    if (status().is_error()) {
        return;
    }
    m_stream->push_context(type);
    auto ctxt = CsvSerializerContext(m_stream, m_status, m_flags);
    serialize(ctxt, value);
    if (m_status->is_ok()) {
        m_stream->pop_context(type);
    }
}

template <class Iter>
void CsvSerializerObject::add_list(const std::string& type, Iter a, Iter b)
{
    if (status().is_error()) {
        return;
    }
    auto list = std::make_shared<CsvStreamStringWriter>(m_flags);
    list->push_context(m_stream->full_context(type));
    { // use scope so that we can cleanly move the string out of the shared_ptr below
        auto ctxt = CsvSerializerContext(list, m_status, m_flags);
        auto obj  = ctxt.create_object("List");
        obj.add_element("Size", std::distance(a, b));
        for (auto itr = a; itr != b; ++itr) {
            obj.add_element("Item", *itr);
        }
    }
    if (m_status->is_ok()) {
        list->pop_context(m_stream->full_context(type));
    }
    add_element(type, std::move(*list).string());
}

template <class T>
void CsvSerializerObject::add_optional(const std::string& type, const T* value)
{
    if (status().is_error()) {
        return;
    }
    auto optional = std::make_shared<CsvStreamStringWriter>(m_flags);
    optional->push_context(m_stream->full_context(type));
    { // use scope so that we can cleanly move the string out of the shared_ptr below
        auto ctxt = CsvSerializerContext(optional, m_status, m_flags);
        auto obj  = ctxt.create_object("Optional");
        obj.add_element("Exists", (bool)value);
        if (value) {
            obj.add_element("Value", *value);
        }
    }
    if (m_status->is_ok()) {
        optional->pop_context(m_stream->full_context(type));
    }
    add_element(type, std::move(*optional).string());
}

template <class T>
    requires(!IsTriviallyCsvWritable<T>)
IOResult<T> CsvSerializerObject::expect_element(const std::string& type, Tag<T> tag)
{
    if (status().is_error() && status().code() != CsvGlyph::scan_only_code) {
        return failure(*m_status);
    }
    m_stream->push_context(type);
    auto ctxt   = CsvSerializerContext(m_stream, m_status, m_flags);
    auto result = capture_status(deserialize(ctxt, tag));
    if (m_status->is_ok() || status().code() == CsvGlyph::scan_only_code) {
        m_stream->pop_context(type);
    }
    return result;
}

template <class T>
IOResult<boost::optional<T>> CsvSerializerObject::expect_optional(const std::string& type, Tag<T> tag)
{
    if (m_stream->has_flag(IOF_CSV_ScanOnly)) {
        // read and error out, to prevent calling constructors etc.
        mio::unused(m_stream->read(type));
        return failure(CsvGlyph::scan_only_code);
    }
    if (status().is_error()) {
        return failure(*m_status);
    }
    BOOST_OUTCOME_TRY(auto&& read_result, capture_status(m_stream->read(type)));
    auto optional = std::make_shared<CsvStreamStringReader>(read_result, m_flags);
    auto ctxt     = CsvSerializerContext(optional, m_status, m_flags);
    auto obj      = ctxt.expect_object("Optional");
    BOOST_OUTCOME_TRY(auto&& exists, capture_status(obj.expect_element("Exists", Tag<bool>{})));
    boost::optional<T> value{};
    if (exists) {
        BOOST_OUTCOME_TRY(value, capture_status(obj.expect_element("Value", tag)));
    }
    return success(value);
}

template <class T>
IOResult<std::vector<T>> CsvSerializerObject::expect_list(const std::string& type, Tag<T> tag)
{
    if (m_stream->has_flag(IOF_CSV_ScanOnly)) {
        // read and error out, to prevent calling constructors etc.
        mio::unused(m_stream->read(type));
        return failure(CsvGlyph::scan_only_code);
    }
    if (status().is_error()) {
        return failure(*m_status);
    }
    BOOST_OUTCOME_TRY(auto&& read_result, capture_status(m_stream->read(type)));
    auto list = std::make_shared<CsvStreamStringReader>(read_result, m_flags);
    auto ctxt = CsvSerializerContext(list, m_status, m_flags);
    auto obj  = ctxt.expect_object("List");

    BOOST_OUTCOME_TRY(auto&& size, capture_status(obj.expect_element("Size", Tag<size_t>{})));
    std::vector<T> ts;
    ts.reserve(size);
    for (size_t itr = 0; itr < size; ++itr) {
        BOOST_OUTCOME_TRY(auto&& item, capture_status(obj.expect_element("Item", tag)));
        ts.emplace_back(std::move(item));
    }
    return success(ts);
}

template <class T>
IOResult<void> serialize_csv(std::ostream& csv_output, const T& t, int flags = 0)
{

    CsvSerializerContext ctxt(std::make_shared<CsvStreamWriter>(csv_output, flags), std::make_shared<IOStatus>(),
                              flags);
    serialize(ctxt, t);
    if (ctxt.status().is_ok()) {
        return success();
    }
    return failure(ctxt.status());
}

template <class T>
IOResult<T> deserialize_csv(std::istream& csv_input, Tag<T> tag, int flags = 0)
{
    const auto scan_flags = flags | IOF_CSV_ScanOnly;
    auto scanner          = std::make_shared<CsvHeaderScanner>(scan_flags, ':');
    CsvSerializerContext scanner_ctxt(scanner, std::make_shared<IOStatus>(), scan_flags);
    auto scan_result = deserialize(scanner_ctxt, tag);
    // FIXME: test this. the scanner is kind of a hack
    if (scan_result || scan_result.error().code() != CsvGlyph::scan_only_code) {
        return failure(scan_result.error().code(), "Scanning the header failed. This should never happen. (message=\"" +
                                                       scan_result.error().message() + "\")");
    }
    auto header = std::move(*scanner).get_header();
    CsvSerializerContext ctxt(std::make_shared<CsvStreamReader>(csv_input, header, flags), std::make_shared<IOStatus>(),
                              flags);
    if (flags & IOF_CSV_ScanOnly) {
        log_error("Do not set IOF_CSV_ScanOnly manually, it will likely not result in useful output!");
    }
    return deserialize(ctxt, tag);
}

template <class T>
IOResult<void> write_csv(std::filesystem::path path, const T& t, int flags = 0)
{
    std::ofstream ofile(path);
    if (!ofile.is_open()) {
        return failure(StatusCode::FileNotFound, "Failed to open file " + path.generic_string());
    }
    return serialize_csv(ofile, t, flags);
}

template <class T>
IOResult<T> read_csv(std::filesystem::path path, unsigned skip_rows, Tag<T> tag, int flags = 0)
{
    std::ifstream ifile(path);
    if (!ifile.is_open()) {
        return failure(StatusCode::FileNotFound, "Failed to open file " + path.generic_string());
    }
    for (unsigned i = 0; i < skip_rows; i++) {
        ifile.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    }
    return deserialize_csv(ifile, tag, flags);
}

template <class T>
IOResult<T> read_csv(std::filesystem::path path, Tag<T> tag, int flags = 0)
{
    return read_csv(path, 0, tag, flags);
}

} // namespace mio

#endif

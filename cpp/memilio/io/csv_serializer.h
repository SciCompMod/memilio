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
#ifndef MIO_IO_BINARY_SERIALIZER_H
#define MIO_IO_BINARY_SERIALIZER_H

#include "memilio/io/io.h"
#include "memilio/io/serializer_base.h"
#include "memilio/utils/compiler_diagnostics.h"
#include "memilio/utils/logging.h"

#include <algorithm>
#include <boost/smart_ptr/make_shared_array.hpp>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ios>
#include <istream>
#include <iterator>
#include <list>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

namespace mio
{

// namespace for fixed special values
namespace CsvGlyph
{

static constexpr std::string_view line_feed     = "\r\n"; // use CRLF, independent of platorm
static constexpr std::string::value_type delim  = ','; // a simple comma, no spaces
static constexpr std::string::value_type quote  = '"';
static constexpr std::string_view escape_list   = ",\"\r\n"; // characters to escape
static constexpr std::string use_parent_context = "\0"; // a string indicating that the context did not change

} // namespace CsvGlyph

enum CsvIOFlags
{
    IOF_CSV_DisableHeader       = 1 << 0,
    IOF_CSV_WriteTrailingComma  = 1 << 0,
    IOF_CSV_OnlyUseTypeInHeader = 1 << 1,
};

// handling both input and output would require handling several special cases (lists, optionals) and annoying
// workarounds (istream vs. ostream). using a virtual class allows specializing for a single purpose
class CsvStreamBase
{
public:
    struct List {
    };
    struct Optional {
    };

    CsvStreamBase(char context_delim = ':')
        : m_delim(context_delim)
        , m_write_header(true)
    {
    }
    virtual ~CsvStreamBase() = default;

    void write(const std::string& type, std::string value)
    {
        // write header if needed
        if (m_write_header) {
            m_header.emplace_back(full_context(type));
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
        return m_context.empty();
    }

    std::string current_context() const
    {
        if (is_top_level()) {
            return {};
        }
        return m_context.back();
    }

    std::string full_context() const
    {
        if (is_top_level()) {
            return {};
        }
        auto c        = m_context.begin();
        std::string s = *c++;
        for (; c != m_context.end(); ++c) {
            s += m_delim + *c;
        }
        return s;
    }

    std::string full_context(std::string type) const
    {
        return is_top_level() ? type : full_context() + m_delim + type;
    }

    void disable_header()
    {
        m_write_header = false;
        m_header.clear();
    }

    void push_context(std::string type)
    {
        assert((!type.empty()) && "Malformed serialize call");

        m_context.emplace_back(std::move(type));
    }

    void pop_context()
    {
        assert(m_context.size() > 0); // should never fail
        m_context.pop_back();
        // when reaching top level (again), finalize row
        if (is_top_level()) {
            finalize_row();
        }
    }

    // rfc 4180 compliant
    static void write_csv_value(std::ostream& out, std::string_view str)
    {
        size_t pos = str.find_first_of(CsvGlyph::escape_list);
        if (pos == std::string::npos) {
            out << std::move(str);
            return;
        }
        size_t last_pos = 0;
        pos             = str.find(CsvGlyph::quote, pos); // check if pos is a ", or find next
        out << CsvGlyph::quote;
        while (pos != std::string::npos) {
            out << str.substr(last_pos, pos - last_pos) << CsvGlyph::quote;
            last_pos = pos;
            pos      = str.find(CsvGlyph::quote, pos + 1); // find next "
        }
        out << str.substr(last_pos) << CsvGlyph::quote;
    }

    IOResult<void> read_csv_row(std::istream& in)
    {
        std::string line;
        std::getline(in, line);
        if (!in) {
            return failure(StatusCode::EndOfFile, "Reached end of Table");
        }
        if (line.back() == CsvGlyph::line_feed.front()) { // remove carriage return
            line.pop_back();
        }
        if (line.back() == CsvGlyph::delim) { // remove trailing ,
            line.pop_back();
        }

        size_t pos = 0;
        std::string value;
        while (pos < line.size()) {
            if (line[pos] == CsvGlyph::quote) {
                auto pos2 = line.find(CsvGlyph::quote, pos + 1);
                // search for the final quote, while handling escaped quotes and newlines
                while ((pos2 + 1 < line.size() && line[pos2 + 1] == CsvGlyph::quote) || pos2 == std::string::npos) {
                    if (pos2 == std::string::npos) {
                        value.append(line.begin() + pos + 1, line.end());
                        value += '\n';
                        line.clear();
                        if (!std::getline(in, line)) {
                            return failure(StatusCode::InvalidValue,
                                           "Unexpected read error while looking for double quote.");
                        }
                        pos =
                            -1; // TODO: needed to negate skipping unwanted chars. switch to unsigned so this does not under/overflow?
                        pos2 = line.find(CsvGlyph::quote, 0);
                    }
                    else {
                        value.append(line.begin() + pos + 1, line.begin() + pos2 + 1);
                        pos  = pos2 + 1;
                        pos2 = line.find(CsvGlyph::quote, pos + 1);
                    }
                }
                if (pos2 == line.size() - 1) { // end of line
                    value.append(line.begin() + pos + 1, line.end() - 1);
                    pos = std::string::npos;
                }
                else if (line[pos2 + 1] == CsvGlyph::delim) { // next value
                    value.append(line.begin() + pos + 1, line.begin() + pos2);
                    pos = pos2 + 2;
                }
                else {
                    return failure(StatusCode::InvalidValue, "Encountered non-standard formatting (see RFC 4180).");
                }
            }
            else {
                auto pos2 = line.find(CsvGlyph::delim, pos + 1);
                if (pos2 == std::string::npos) {
                    value.append(line.begin() + pos, line.end());
                    pos = pos2;
                }
                else {
                    value.append(line.begin() + pos, line.begin() + pos2);
                    pos = pos2 + 1;
                }
            }
            m_row.emplace_back();
            std::swap(value, m_row.back());
        }
        return success();
    }

protected:
    virtual void finalize_row() = 0;

    std::list<std::string> m_context;
    std::vector<std::string> m_row;
    std::vector<std::string> m_header;

    char m_delim;
    bool m_write_header;
};

class CsvStreamWriter : public CsvStreamBase
{
public:
    CsvStreamWriter(std::ostream& out, char context_delim = ':')
        : CsvStreamBase(context_delim)
        , m_stream(out)
    {
    }

protected:
    void finalize_row() override
    {
        if (m_write_header) {
            auto header_itr = m_header.begin();
            m_stream << *header_itr++;
            for (; header_itr != m_header.end(); ++header_itr) {
                m_stream << CsvGlyph::delim << *header_itr;
            }
            m_stream << CsvGlyph::line_feed;
            m_write_header = false;
        }
        auto row_itr = m_row.begin();
        write_csv_value(m_stream, *row_itr);
        row_itr++;
        for (; row_itr != m_row.end(); ++row_itr) {
            m_stream << CsvGlyph::delim;
            write_csv_value(m_stream, *row_itr);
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
    CsvStreamStringWriter()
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
            m_stream << CsvGlyph::delim;
            write_csv_value(m_stream, *row_itr);
        }
        m_row.clear();
    }

private:
    std::ostringstream m_stream;
};

class CsvStreamReader : public CsvStreamBase
{

public:
    CsvStreamReader(std::istream& in, char context_delim = ':')
        : CsvStreamBase(context_delim)
        , m_row_position(0)
        , m_stream(in)
    {
        disable_header();
        m_stream.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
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

    // make a scan-header reader to "quickly" go through all deserialize calls to collect context:type words?
    // create and pass this map to allow reordering?
protected:
    void finalize_row() override
    {
        m_row.clear();
    }

private:
    size_t m_row_position;
    std::istream& m_stream;
};

class CsvStreamStringReader : public CsvStreamBase
{

public:
    CsvStreamStringReader(std::string input, char context_delim = ':')
        : CsvStreamBase(context_delim)
        , m_row_position(0)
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
    size_t m_row_position;
    std::istringstream m_stream;
};

template <class T>
concept IsTriviallyCsvWritable = std::is_scalar_v<T> || std::is_convertible_v<T, std::string>;

class CsvSerializerObject : public SerializerBase
{
public:
    CsvSerializerObject(std::shared_ptr<IOStatus> status, int flags, std::shared_ptr<CsvStreamBase> stream,
                        std::string type)
        : SerializerBase(status, flags)
        , m_stream(std::move(stream))
        , m_new_context(type != CsvGlyph::use_parent_context)
    {
        assert(m_stream != nullptr);
        assert(m_status != nullptr);
        if (m_new_context) {
            m_stream->push_context(std::move(type));
        }
    }

    CsvSerializerObject() = delete;

    ~CsvSerializerObject()
    {
        if (m_new_context && status().is_ok()) {
            m_stream->pop_context();
        }
    }

    template <IsTriviallyCsvWritable T>
    static IOResult<std::string> convert_to_string(const T& value)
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
                return failure(StatusCode::InvalidValue, "Failed to parse value into string.");
            }
            return std::move(sstream).str();
        }
    }

    template <IsTriviallyCsvWritable T>
    static IOResult<void> convert_from_string(std::string s, T& value)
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
                return failure(StatusCode::InvalidValue, "Failed to parse \"" + s + "\" into a value.");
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
    bool m_new_context;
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
        return {m_status, m_flags, m_stream, std::move(type)};
    }

    CsvSerializerObject expect_object(std::string type)
    {
        return {m_status, m_flags, m_stream, std::move(type)};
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
    m_stream->pop_context();
}

template <class Iter>
void CsvSerializerObject::add_list(const std::string& type, Iter a, Iter b)
{
    if (status().is_error()) {
        return;
    }
    auto list = std::make_shared<CsvStreamStringWriter>();
    { // use scope so that we can cleanly move the string out of the shared_ptr below
        auto ctxt = CsvSerializerContext(list, m_status, m_flags);
        auto obj  = ctxt.create_object("List");
        obj.add_element("Size", std::distance(a, b));
        for (auto itr = a; itr != b; ++itr) {
            obj.add_element("Item", *itr);
        }
    }
    add_element(type, std::move(*list).string());
}

template <class T>
void CsvSerializerObject::add_optional(const std::string& type, const T* value)
{
    if (status().is_error()) {
        return;
    }
    auto optional = std::make_shared<CsvStreamStringWriter>();
    { // use scope so that we can cleanly move the string out of the shared_ptr below
        auto ctxt = CsvSerializerContext(optional, m_status, m_flags);
        auto obj  = ctxt.create_object("Optional");
        obj.add_element("Exists", (bool)value);
        if (value) {
            obj.add_element("Value", *value);
        }
    }
    add_element(type, std::move(*optional).string());
}

template <class T>
    requires(!IsTriviallyCsvWritable<T>)
IOResult<T> CsvSerializerObject::expect_element(const std::string& type, Tag<T> tag)
{
    if (status().is_error()) {
        return failure(*m_status);
    }
    m_stream->push_context(type);
    auto ctxt   = CsvSerializerContext(m_stream, m_status, m_flags);
    auto result = deserialize(ctxt, tag);
    m_stream->pop_context();
    return result;
}

template <class T>
IOResult<boost::optional<T>> CsvSerializerObject::expect_optional(const std::string& type, Tag<T> tag)
{
    if (status().is_error()) {
        return failure(*m_status);
    }
    BOOST_OUTCOME_TRY(auto&& read_result, capture_status(m_stream->read(type)));
    auto optional = std::make_shared<CsvStreamStringReader>(read_result);
    auto ctxt     = CsvSerializerContext(optional, m_status, m_flags);
    auto obj      = ctxt.expect_object("Optional");
    BOOST_OUTCOME_TRY(auto&& exists, capture_status(obj.expect_element("Exists", Tag<bool>{})));
    if (exists) {
        BOOST_OUTCOME_TRY(auto&& value, capture_status(obj.expect_element("Value", tag)));
        return success(value);
    }
    return success(boost::optional<T>{});
}

template <class T>
IOResult<std::vector<T>> CsvSerializerObject::expect_list(const std::string& type, Tag<T> tag)
{
    if (status().is_error()) {
        return failure(*m_status);
    }
    BOOST_OUTCOME_TRY(auto&& read_result, capture_status(m_stream->read(type)));
    auto list = std::make_shared<CsvStreamStringReader>(read_result);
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

    CsvSerializerContext ctxt(std::make_shared<mio::CsvStreamWriter>(csv_output), std::make_shared<mio::IOStatus>(),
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
    CsvSerializerContext ctxt(std::make_shared<mio::CsvStreamReader>(csv_input), std::make_shared<mio::IOStatus>(),
                              flags);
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
IOResult<T> read_csv(std::filesystem::path path, Tag<T> tag, int flags = 0)
{
    std::ifstream ifile(path);
    if (!ifile.is_open()) {
        return failure(StatusCode::FileNotFound, "Failed to open file " + path.generic_string());
    }
    return deserialize_csv(ifile, tag, flags);
}

} // namespace mio

#endif

# MEmilio C++ (adds to the root CLAUDE.md)

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug          # run from cpp/
cmake --build build --target memilio-test -j 8        # only the test binary
./build/bin/memilio-test --gtest_filter='TestOdeSir.*'
```

- Useful options: `-DMEMILIO_BUILD_EXAMPLES=OFF`, `-DMEMILIO_ENABLE_OPENMP=ON`, `-DMEMILIO_ENABLE_HDF5=OFF` (if HDF5
  is missing), `-DMEMILIO_SANITIZE_ADDRESS=ON`, `-DMEMILIO_SANITIZE_UNDEFINED=ON`.
- `MEMILIO_ENABLE_WARNINGS_AS_ERRORS` is ON by default. Fix warnings, never silence them.
- Dependencies (Eigen, Boost, spdlog, JsonCpp, GoogleTest) are bundled and fetched by CMake. Do not add new ones.
- Before calling a change done, run the tests with and without OpenMP if the code is parallel or touches the graph
  simulation.

## Tests

- GoogleTest. Test files are `cpp/tests/test_<topic>.cpp`.
- A new test file must be added to the `TESTSOURCES` list in `cpp/tests/CMakeLists.txt`, or it is never compiled.
- Code that is templated on the floating point type should be tested with typed tests, including the AD type
  (see `test_math_floating_point.cpp` for the pattern with `float`, `double` and `ad::gt1s<double>::type`).
- Load input files with `load_test_data.h`; files written during tests go through `temp_file_register.h`.
- Tests check what the code should do, derived from the documentation and the maths, not just its current output.
  If the current behaviour looks wrong, write the test for the intended behaviour, mark it clearly, and ask.
- Use `EXPECT_NEAR` with a tolerance justified in a comment; do not pick tolerances to make a test pass.

## Coding guidelines (from docs/source/development.rst)

- C++20. Everything in the `mio` namespace (models in sub-namespaces such as `mio::osir`).
- Classes `CamelCase`; functions, methods, variables `snake_case`; concepts with a boolean prefix (`IsMyClass`,
  `HasMyFunction`); private members with `m_` prefix.
- One output: return it. Several outputs: pass by reference. Allocating functions return `T`, modifying ones take `T&`.
- No exceptions (they can deadlock MPI). Use logging or return codes (`IOResult` in the io module).
- No `printf` or `std::cout` for diagnostics. Use `logging.h`: `mio::log_info`, `mio::log_warning`,
  `mio::log_error`, `mio::log_debug`.
- Include guards from the capitalised path: `memilio/utils/test.h` -> `MIO_UTILS_TEST_H`.
- Include order: own header, same library, specific third party (Eigen, HDF5), standard library.
- Formatting: `clang-format` with the repo's `.clang-format` (4 spaces, 120 columns, braces on new lines for classes
  and functions). Very old clang-format versions fail on this style file.
- Keep the licence header that every source file starts with. New files use the same header and list the authors
  the human tells you; do not invent author names.

## Doxygen

- Every new or changed function has a Doxygen comment with an explicit `@brief`, details on the next line.
- Lines start with a capital letter and end with a dot.
- `@param[in]`, `@param[out]` or `@param[in, out]` for every parameter.
- Plurals of class names as `Household%s`; enums referenced as `#EnumName`.
- Member variables get a short `///< description`.

## Model code

- Model equations, parameter defaults and numerical schemes are scientific decisions. Follow the "stop and ask"
  rules in the root CLAUDE.md: plan first, explain the maths, wait for approval.
- When changing a model, run that model's tests and its example in `cpp/examples/`, and report any change in output.
- ABM changes: check the benchmark results as described in the development docs and report before and after numbers.

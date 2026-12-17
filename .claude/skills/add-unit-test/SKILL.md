---
name: add-unit-test
description: Add GoogleTest unit tests for an existing, untested or under-tested MEmilio C++ function or header. Use when asked to "add tests for", "cover", or "write unit tests for" C++ code in cpp/memilio or cpp/models.
---

# Add a unit test to MEmilio C++

Owner: [name]. Change this skill only through a PR.

## 1. Understand before writing

1. Read the header and its Doxygen comments. Write down, in your reply, what the function *should* do according to
   its documentation and the maths, including edge cases (empty input, single element, boundaries, values outside
   the range).
2. Search `cpp/tests/` for existing tests of this code (`grep -rn "<function name>" cpp/tests`). Extend an existing
   test file if one fits; otherwise create `cpp/tests/test_<topic>.cpp`.
3. If the documented behaviour and the actual code disagree, stop and report it. Do not decide which one is right.

## 2. Write the tests

- Copy the licence header from a neighbouring test file. Leave the author line as `[author]` for the human to fill.
- One `TEST` per behaviour, named after the behaviour (`TEST(TestInterpolation, ValueBeforeFirstNodeIsFirstValue)`).
- Expected values come from hand calculation, written as a short comment next to the assertion. Never copy the
  current output of the code into the expectation.
- Floating point: `EXPECT_NEAR` with a tolerance and a one-line reason for its size. Templated on the floating point
  type? Use a typed test with `float`, `double` and `ad::gt1s<double>::type`, as in `test_math_floating_point.cpp`.
- A new file goes into `TESTSOURCES` in `cpp/tests/CMakeLists.txt` (keep the file's line endings).

## 3. Check

```bash
cmake --build cpp/build --target memilio-test -j 8
./cpp/build/bin/memilio-test --gtest_filter='<YourSuite>.*'
```

Also check that each new test can fail: temporarily break the expectation once, see it fail, then restore it.
Mention in your summary that you did this.

## 4. Report

- Which behaviours are now covered, and which are not.
- Any place where the code looked wrong or the documentation was unclear. Mark these as questions for a human.
- Do not commit or push unless asked.

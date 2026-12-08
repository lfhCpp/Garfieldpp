#ifndef G_TEST_ASSERT_H
#define G_TEST_ASSERT_H

/// Minimal, dependency-free check macros for the Garfield++ tests.
///
/// A failing check prints a message (including the source location) and
/// increments a counter, but does not abort, so that a single run reports
/// all problems. Return TEST_SUMMARY(name) from main.
///
/// EXPECT_TRUE/FALSE, EXPECT_NEAR (absolute tolerance), EXPECT_CLOSE
/// (relative tolerance), EXPECT_EQUAL, EXPECT_LT/LE/GT/GE, EXPECT_THROW and
/// EXPECT_NO_THROW are available. Each returns true if the check passed, so
/// that a test can bail out after a failed precondition:
///
///   if (!EXPECT_TRUE(medium.Initialise())) return;
///
///   #include "Assert.hh"
///   int main() {
///     EXPECT_NEAR(cmp.ElectricField(...), v / d, 1.e-6 * v / d);
///     return TEST_SUMMARY("MyComponent.test");
///   }

#include <cmath>
#include <iostream>
#include <string>

namespace Testing {

inline unsigned int& Failures() {
  static unsigned int nFailures = 0;
  return nFailures;
}

inline bool Report(const char* file, const int line, const std::string& what) {
  std::cerr << file << ":" << line << ": " << what << "\n";
  ++Failures();
  return false;
}

inline bool CheckTrue(const char* file, const int line, const char* expr,
                      const bool value, const bool expected) {
  if (value == expected) return true;
  return Report(file, line, std::string(expr) + " is " +
                                (value ? "true" : "false") + ", expected " +
                                (expected ? "true" : "false") + ".");
}

/// Compare two numbers with an absolute tolerance. Values that are not
/// finite (in particular NaN) never compare equal.
inline bool CheckNear(const char* file, const int line, const char* expr1,
                      const char* expr2, const double value1,
                      const double value2, const double tol) {
  const double diff = std::abs(value1 - value2);
  if (std::isfinite(diff) && diff <= tol) return true;
  return Report(file, line, std::string(expr1) + " = " +
                                std::to_string(value1) + ", " + expr2 + " = " +
                                std::to_string(value2) + ", difference " +
                                std::to_string(diff) + " > " +
                                std::to_string(tol) + ".");
}

/// Compare two numbers with a relative tolerance (with respect to the
/// magnitude of the reference value, the second argument).
inline bool CheckClose(const char* file, const int line, const char* expr1,
                       const char* expr2, const double value1,
                       const double value2, const double eps) {
  return CheckNear(file, line, expr1, expr2, value1, value2,
                   eps * std::abs(value2));
}

/// Compare two numbers with a relational operator, reporting both values.
/// The comparison is done here so that the macro evaluates its arguments
/// only once.
template <typename T1, typename T2, typename Compare>
inline bool CheckCompare(const char* file, const int line, const char* expr1,
                         const char* op, const char* expr2, const T1& value1,
                         const T2& value2, Compare compare) {
  if (compare(value1, value2)) return true;
  std::cerr << file << ":" << line << ": expected " << expr1 << " " << op
            << " " << expr2 << ", but " << expr1 << " = " << value1 << " and "
            << expr2 << " = " << value2 << ".\n";
  ++Failures();
  return false;
}

template <typename T>
inline bool CheckEqual(const char* file, const int line, const char* expr1,
                       const char* expr2, const T& value1, const T& value2) {
  if (value1 == value2) return true;
  std::cerr << file << ":" << line << ": " << expr1 << " = " << value1 << ", "
            << expr2 << " = " << value2 << ".\n";
  ++Failures();
  return false;
}

inline int Summary(const std::string& name) {
  const unsigned int nFailures = Failures();
  if (nFailures == 0) {
    std::cout << name << ": all checks passed.\n";
    return 0;
  }
  std::cerr << name << ": " << nFailures << " check(s) failed.\n";
  return 1;
}

}  // namespace Testing

#define EXPECT_TRUE(expr) \
  Testing::CheckTrue(__FILE__, __LINE__, #expr, static_cast<bool>(expr), true)
#define EXPECT_FALSE(expr) \
  Testing::CheckTrue(__FILE__, __LINE__, #expr, static_cast<bool>(expr), false)
#define EXPECT_NEAR(val1, val2, tol) \
  Testing::CheckNear(__FILE__, __LINE__, #val1, #val2, (val1), (val2), (tol))
#define EXPECT_CLOSE(val1, val2, eps) \
  Testing::CheckClose(__FILE__, __LINE__, #val1, #val2, (val1), (val2), (eps))
#define EXPECT_EQUAL(val1, val2) \
  Testing::CheckEqual(__FILE__, __LINE__, #val1, #val2, (val1), (val2))
#define EXPECT_LT(val1, val2)                                            \
  Testing::CheckCompare(__FILE__, __LINE__, #val1, "<", #val2, (val1),   \
                        (val2), [](auto a, auto b) { return a < b; })
#define EXPECT_LE(val1, val2)                                            \
  Testing::CheckCompare(__FILE__, __LINE__, #val1, "<=", #val2, (val1),  \
                        (val2), [](auto a, auto b) { return a <= b; })
#define EXPECT_GT(val1, val2)                                            \
  Testing::CheckCompare(__FILE__, __LINE__, #val1, ">", #val2, (val1),   \
                        (val2), [](auto a, auto b) { return a > b; })
#define EXPECT_GE(val1, val2)                                            \
  Testing::CheckCompare(__FILE__, __LINE__, #val1, ">=", #val2, (val1),  \
                        (val2), [](auto a, auto b) { return a >= b; })

/// Check that a statement throws an exception of the given type.
#define EXPECT_THROW(statement, exception)                          \
  do {                                                              \
    bool caught = false;                                            \
    try {                                                           \
      statement;                                                    \
    } catch (const exception&) {                                    \
      caught = true;                                                \
    }                                                               \
    Testing::CheckTrue(__FILE__, __LINE__,                          \
                       #statement " throws " #exception, caught,    \
                       true);                                       \
  } while (false)

/// Check that a statement does not throw a Garfield exception.
#define EXPECT_NO_THROW(statement)                                     \
  do {                                                                 \
    bool caught = false;                                               \
    try {                                                              \
      statement;                                                       \
    } catch (const Garfield::Exception&) {                             \
      caught = true;                                                   \
    }                                                                  \
    Testing::CheckTrue(__FILE__, __LINE__, #statement " throws", caught, \
                       false);                                         \
  } while (false)

#define TEST_SUMMARY(name) Testing::Summary(name)

#endif

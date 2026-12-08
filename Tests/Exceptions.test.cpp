#include "Garfield/Exceptions.hh"

#include <string>

#include "Assert.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/GeometrySimple.hh"

namespace {

int ThrowingFunction() { throw Garfield::Exception("myfunction failed"); }

/// The message must contain the text passed to the constructor as well as
/// the source location at which the exception was thrown.
void TestMessage() {
  try {
    ThrowingFunction();
    EXPECT_TRUE(false);  // Not reached.
  } catch (const Garfield::Exception& e) {
    const std::string msg = e.what();
    EXPECT_TRUE(msg.find("myfunction failed") != std::string::npos);
    EXPECT_TRUE(msg.find("Exceptions.test.cpp") != std::string::npos);
    // Calling what() twice must give the same message.
    EXPECT_TRUE(msg == std::string(e.what()));
  }
}

/// A Garfield exception must be catchable as a standard exception.
void TestStandardException() {
  try {
    ThrowingFunction();
    EXPECT_TRUE(false);  // Not reached.
  } catch (const std::runtime_error& e) {
    EXPECT_TRUE(std::string(e.what()).find("myfunction failed") !=
                std::string::npos);
  }
}

/// Invalid arguments are signalled by an exception, valid ones are not.
void TestLibraryException() {
  Garfield::ComponentConstant cmp;
  EXPECT_THROW(cmp.SetGeometry(nullptr), Garfield::Exception);
  // Asking for a medium without a geometry is an error, too.
  EXPECT_THROW(cmp.GetMedium(0., 0., 0.), Garfield::Exception);
  Garfield::GeometrySimple geo;
  EXPECT_NO_THROW(cmp.SetGeometry(&geo));
  EXPECT_NO_THROW(cmp.GetMedium(0., 0., 0.));
}

}  // namespace

int main() {
  TestMessage();
  TestStandardException();
  TestLibraryException();
  return TEST_SUMMARY("Exceptions.test");
}

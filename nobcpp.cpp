// Build script of fields (https://github.com/FelixKimmerle/nobcpp):
//
//     c++ -std=c++20 -o nobcpp nobcpp.cpp     once, it rebuilds itself afterwards
//     ./nobcpp                                build everything (debug)
//     ./nobcpp run tests                      the unit tests
//     ./nobcpp run eigen_tests                the tests of the Eigen adapter
//     ./nobcpp run demo
//     ./nobcpp release run linear_algebra     worked examples with matrices
//
// Options of this script (./nobcpp help lists them):
//     --no-eigen    without eigen_tests and linear_algebra, nothing is downloaded
#include "nobcpp.hpp"

int main(int argc, char** argv)
{
    nob::rebuild_self(__FILE__, argc, argv, {"nobcpp.hpp"});

    nob::Build b(argc, argv);
    b.flags.std = 20;
    b.flags.warnings = nob::Warnings::Extra;

    auto fields = b.header_lib("fields", "include");

    auto demo = b.executable("demo");
    demo->add_source("examples/main.cpp");
    demo->link(fields);

    auto tests = b.executable("tests");
    tests->add_source("tests/tests.cpp");
    tests->link(fields);

    // Only include/fields/eigen.hpp needs Eigen, the rest of the library has no dependencies.
    if (b.flag("eigen", true, "fetch Eigen and build the example and the tests of the Eigen adapter"))
    {
        auto eigen_src = b.fetch("eigen", {.git = "https://gitlab.com/libeigen/eigen", .ref = "5.0.1"});
        auto eigen = b.header_lib("eigen", eigen_src->dir(), /*system=*/true);

        auto linear_algebra = b.executable("linear_algebra");
        linear_algebra->add_source("examples/linear_algebra.cpp");
        linear_algebra->link(fields).link(eigen);

        auto eigen_tests = b.executable("eigen_tests");
        eigen_tests->add_source("tests/eigen_tests.cpp");
        eigen_tests->link(fields).link(eigen);
    }

    return b.run();
}

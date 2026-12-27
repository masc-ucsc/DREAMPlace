load("@rules_cc//cc:defs.bzl", "cc_library")

cc_library(
    name = "graph",
    srcs = ["lemon/base.cc"],
    hdrs = glob(
        ["lemon/**/*.h"],
        exclude = [
            "lemon/cbc.h",
            "lemon/clp.h",
            "lemon/cplex.h",
            "lemon/glpk.h",
            "lemon/lp*.h",
            "lemon/soplex.h",
        ],
    ),
    includes = ["."],
    visibility = ["//visibility:public"],
)

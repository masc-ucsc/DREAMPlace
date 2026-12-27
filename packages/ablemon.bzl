"""Pinned abLEMON graph library for DREAMPlace and plain-repository hosts."""

def _ablemon_impl(ctx):
    pin = json.decode(ctx.read(ctx.attr._pin))
    version = pin["version"]
    ctx.download_and_extract(
        url = "https://github.com/dmeoli/abLEMON/archive/refs/tags/{}.tar.gz".format(version),
        sha256 = pin["sha256"],
        stripPrefix = "abLEMON-" + version,
    )

    # Static C++17+ graph subset of abLEMON's CMake config.h and export.h.
    ctx.file("lemon/config.h", """\
#pragma once
#define LEMON_VERSION "{}"
#define LEMON_HAVE_LONG_LONG 1
#define LEMON_STATIC_DEFINE 1
#define LEMON_DATA
#define LEMON_CONSTANT inline constexpr
""".format(version), executable = False)
    ctx.symlink(ctx.attr._build_file, "BUILD.bazel")

ablemon_repository = repository_rule(
    implementation = _ablemon_impl,
    attrs = {
        "_build_file": attr.label(default = Label("//packages:ablemon.BUILD")),
        "_pin": attr.label(default = Label("//packages:ablemon.json")),
    },
)

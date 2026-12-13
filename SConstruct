"""Build the public PD2 applications using Python 3 and SCons."""

import datetime
import glob
import json
import os
from pathlib import Path
import platform
import re
import shlex
import subprocess
import sys

from SCons.Script import Action, AddOption, Alias, AlwaysBuild, ARGUMENTS
from SCons.Script import Default, Dir, EnumVariable, Environment, Exit
from SCons.Script import GetOption, Help, Value, Variables

ROOT = Path(Dir("#").abspath)
sys.path.insert(0, str(ROOT / "site_scons"))
from pd2_build import dependency_prefixes

AddOption("--cxx", dest="cxx", type="string", help="C++ compiler command")
AddOption("--cc", dest="cc", type="string", help="C compiler command")
AddOption("--prefix", dest="prefix", type="string", default="", help="Dependency prefixes")
AddOption("--fast-math", dest="fast_math", action="store_true", default=False,
          help="Opt in to non-IEEE fast-math optimisations")
AddOption("--gprof", dest="gprof", action="store_true", default=False,
          help="Enable gprof profiling on Linux")

variables = Variables(args=ARGUMENTS)
variables.Add(EnumVariable("mode", "Build configuration", "release", allowed_values=("release", "debug")))
variables.Add("boost_suffix", "Optional Boost library suffix, e.g. -mt", "")

system = platform.system()
default_cc, default_cxx = ("clang", "clang++") if system == "Darwin" else ("gcc", "g++")
cxx_aliases = {"gcc": "g++", "clang": "clang++"}
cxx = GetOption("cxx") or ARGUMENTS.get("CXX") or os.environ.get("CXX") or default_cxx
cxx = cxx_aliases.get(cxx, cxx)
cc = GetOption("cc") or ARGUMENTS.get("CC") or os.environ.get("CC") or default_cc
env = Environment(ENV=dict(os.environ), CC=cc, CXX=cxx, variables=variables)
Help(variables.GenerateHelpText(env))

env.Append(CXXFLAGS=["-std=c++17"], CCFLAGS=["-Wall", "-pipe"],
           CPPDEFINES=["USING_SCONS_BUILDER", ("HAVE_INLINE", 1),
                       ("BOOST_FILESYSTEM_VERSION", 3)])
if env["mode"] == "release":
    env.Append(CCFLAGS=["-O2"], CPPDEFINES=["NDEBUG"])
else:
    env.Append(CCFLAGS=["-O0", "-g"])
if system == "Linux":
    env.Append(CCFLAGS=["-pthread"], LINKFLAGS=["-pthread", "-rdynamic"])
if GetOption("fast_math"):
    env.Append(CCFLAGS=["-ffast-math"])
if GetOption("gprof"):
    if system != "Linux":
        print("ERROR: gprof profiling is available only on Linux.")
        Exit(2)
    env.Append(CCFLAGS=["-pg"], LINKFLAGS=["-pg"])

compiler_tag = re.sub(r"[^A-Za-z0-9_.+-]", "_", cxx)
variant = "build/{}-{}".format(env["mode"], compiler_tag)
if GetOption("fast_math"):
    variant += "-fast-math"
if GetOption("gprof"):
    variant += "-gprof"
generated_dir = variant + "/include"

prefixes = dependency_prefixes(system, GetOption("prefix"), os.environ)
include_dirs = [str(prefix / "include") for prefix in prefixes]
library_dirs = []
for prefix in prefixes:
    library_dirs.extend((str(prefix / "lib"), str(prefix / "lib64")))
    library_dirs.extend(sorted(glob.glob(str(prefix / "lib" / "*-linux-gnu"))))
env.AppendUnique(CPPPATH=[generated_dir, "#/src", "#/src/external/eigen/include",
                          "#/src/external/lbfgspp/include", "#/src/external/mtrand/include",
                          "#/src/external/cppitertools/include"] + include_dirs)
env.AppendUnique(CPPPATH=[path for path in os.environ.get("INCLUDE", "").split(os.pathsep) if path])
env.AppendUnique(LIBPATH=library_dirs + [path for path in os.environ.get("LD_LIBRARY_PATH", "").split(os.pathsep) if path])
env.AppendUnique(RPATH=[path for path in library_dirs if Path(path).is_dir()])

boost_headers = {
    "filesystem": "boost/filesystem.hpp",
    "iostreams": "boost/iostreams/filter/gzip.hpp",
    "thread": "boost/thread.hpp",
    "serialization": "boost/archive/binary_oarchive.hpp",
}
library_headers = {
    "boost_" + component + env["boost_suffix"]: header
    for component, header in boost_headers.items()
}
library_headers["z"] = "zlib.h"
if not (GetOption("help") or GetOption("clean") or GetOption("no_exec")):
    config_log = variant + "/config.log"
    config = env.Clone().Configure(conf_dir=variant + "/.sconf_temp", log_file=config_log)
    if not config.CheckCXX() or not config.CheckCXXHeader("LBFGS.h"):
        print("ERROR: C++17 compiler or bundled LBFGS++ headers unavailable. See", config_log)
        Exit(1)
    for library, header in library_headers.items():
        if not config.CheckLibWithHeader(library, header, "C++"):
            print("ERROR: Could not find {} ({}). See {}".format(library, header, config_log))
            print("Set BOOST_ROOT or --prefix if Boost is installed outside the standard paths.")
            Exit(1)
    config.Finish()
env.Append(LIBS=list(library_headers))

try:
    revision = subprocess.check_output(["git", "describe", "--always", "--dirty"], cwd=ROOT,
                                       text=True, stderr=subprocess.DEVNULL).strip()
except (OSError, subprocess.CalledProcessError):
    revision = "unknown"
metadata = {
    "SVN_REV": "",
    "HG_REV": revision,
    "_PRODART_VERSION_": (ROOT / "src/Version.txt").read_text().strip(),
    "SOURCE_DATE_EPOCH": os.environ.get("SOURCE_DATE_EPOCH", ""),
}


def write_metadata(target, source, env):
    values = json.loads(str(source[0]))
    epoch = values.pop("SOURCE_DATE_EPOCH")
    build_time = (datetime.datetime.fromtimestamp(int(epoch), datetime.timezone.utc)
                  if epoch else datetime.datetime.now(datetime.timezone.utc))
    values["_COMPILE_DATE_"] = build_time.strftime("%Y-%m-%d %H:%M:%S UTC")
    definitions = "".join("#define {} {}\n".format(name, json.dumps(value))
                          for name, value in sorted(values.items()))
    Path(str(target[0])).write_text("#pragma once\n" + definitions)
    return 0


build_info = env.Command(generated_dir + "/prodart_build_info.h", Value(json.dumps(metadata, sort_keys=True)),
                         Action(write_metadata, "Generating $TARGET"))


def build_object(build_env, source):
    target = variant + "/objects/" + str(Path(source).with_suffix(""))
    obj = build_env.Object(target=target, source=source)
    if source == "src/prodart_env/prodart_env.cpp":
        build_env.Depends(obj, build_info)
    return obj


source_directories = (
    "backbonebuilder", "movers", "movers/bb_movers", "movers/ca_movers", "movers/fa_movers",
    "pose", "pose_meta", "pose_meta/frag_classify", "pose_utils", "potentials",
    "potentials/bb_potentials", "potentials/ca_potentials", "prodart_env", "protocols",
    "rotamers", "rotamers/sidechain_builders", "simulation", "simulation/bb_mc_protocols",
    "simulation/ca_mc_protocols", "sticks", "utils",
)
sources = sorted(source for directory in source_directories for source in glob.glob("src/" + directory + "/*.cpp"))
sources.append("src/external/mtrand/src/MersenneTwister.cpp")
common_library = env.StaticLibrary(variant + "/pd2", [build_object(env, source) for source in sources])
applications = ("pd2_ca2main", "pd2_loop_model", "pd2_minimise", "pdb_utils", "pd2_train")
programs = []
for name in applications:
    obj = build_object(env, "src/" + name + ".cpp")
    programs.extend(env.Program("bin/" + name, obj + common_library))
Default(programs)

test_sources = sorted(glob.glob("tests/*_tests.cpp"))
if test_sources:
    test_env = env.Clone()
    test_env.AppendUnique(CPPPATH=["#/src/external/catch2"])
    test_sources.append("src/external/catch2/catch_amalgamated.cpp")
    test_objects = [build_object(test_env, source) for source in test_sources]
    test_program = test_env.Program("test_bin/pd2_catch2", test_objects + common_library)
    AlwaysBuild(Alias("check", test_program, Action("./test_bin/pd2_catch2 --warn NoAssertions")))

process_script = Path("tests/process_tests.py")
if process_script.is_file():
    process_command = "{} {}".format(shlex.quote(sys.executable), shlex.quote(str(process_script)))
    AlwaysBuild(Alias("check-process", programs + [env.File(str(process_script))], Action(process_command)))

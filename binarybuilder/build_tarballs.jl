# Note that this script can accept some limited command-line arguments, run
# `julia build_tarballs.jl --help` to see a usage message.
using BinaryBuilder, Pkg

# See https://github.com/JuliaLang/Pkg.jl/issues/2942
# Once this Pkg issue is resolved, this must be removed
uuid = Base.UUID("3161d3a3-bdf6-5164-811a-617609db77b4")
delete!(Pkg.Types.get_last_stdlibs(v"1.13"), uuid)

name = "voropp_wrapper"

function getversion(conf)
    a = b = c = 0
    for l in readlines(conf)
        ln = strip(l) do c; isspace(c) || c == ','; end
        vers = split(ln, ':')
        if vers[1] == "\"major\""
            a = parse(Int, vers[2])
        end
        if vers[1] == "\"minor\""
            b = parse(Int, vers[2])
        end
        if vers[1] == "\"patch\""
            c = parse(Int, vers[2])
        end
    end
    return VersionNumber(a, b, c)
end

basepath = dirname(@__DIR__)
version = getversion(joinpath(basepath, "version.json"))
# Collection of sources required to complete build
sources = [
    GitSource("https://github.com/chr1shr/voro.git", "2cb6cefc690be1c653bfb8e65559ee8441c0b21f"),
    DirectorySource(basepath; target = "voropp-cxxwrap-julia")
]

# Bash recipe for building across all platforms
script = raw"""

cmake_args=(
    -DCMAKE_INSTALL_PREFIX=$prefix
    -DCMAKE_TOOLCHAIN_FILE=${CMAKE_TARGET_TOOLCHAIN}
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON
    -DCMAKE_BUILD_TYPE=Release
    -DVORO_BUILD_EXAMPLES=OFF
    -DVORO_BUILD_CMD_LINE=OFF
    -DVORO_ENABLE_DOXYGEN=OFF
)

if [[ $target == aarch64-apple-darwin* ]]; then
    cmake_args+=(-DCMAKE_OSX_ARCHITECTURES=arm64)
fi

cd $WORKSPACE/srcdir
cd voro
cmake -B build ${cmake_args[@]}
cmake --build build --parallel ${nproc}
cmake --install build
mkdir $prefix/share/licenses/voro && cp LICENSE $prefix/share/licenses/voro

cmake_args=(
    -DCMAKE_INSTALL_PREFIX=$prefix
    -DCMAKE_TOOLCHAIN_FILE=${CMAKE_TARGET_TOOLCHAIN}
    -DJulia_PREFIX=$prefix
    -DCMAKE_BUILD_TYPE=Release
)

if [[ $target == aarch64-apple-darwin* ]]; then
    cmake_args+=(-DCMAKE_OSX_ARCHITECTURES=arm64)
fi

cd ../
cd voropp-cxxwrap-julia
cmake -B build ${cmake_args[@]}
cmake --build build
cmake --install build
install_license $WORKSPACE/srcdir/voropp-cxxwrap-julia/LICENSE
"""

julia_versions = [v"1.10", v"1.11", v"1.12", v"1.13"]
# These are the platforms we will build for by default, unless further
# platforms are passed in on the command line
platforms = [Platform(arch, "linux"; libc = "glibc", julia_version=jv) for arch in ("i686", "x86_64", "aarch64") for jv in julia_versions]

append!(platforms, Platform("x86_64", "windows"; julia_version=jv) for jv in julia_versions)

# macOS (Intel and Apple Silicon).  BinaryBuilder supplies the macOS SDK; when
# running locally, accept its license with BINARYBUILDER_AUTOMATIC_APPLE=true.
append!(platforms, Platform(arch, "macos"; julia_version=jv)
        for arch in ("x86_64", "aarch64") for jv in julia_versions)

platforms = expand_cxxstring_abis(platforms)


# The products that we will ensure are always built
products = [
    LibraryProduct("libvoro++wrap", :libvoropp_wrap)
]

# Dependencies that must be installed before this package can be built
dependencies = [
    Dependency("libcxxwrap_julia_jll"; compat="0.14.7"),
    BuildDependency("libjulia_jll"),
    Dependency("CompilerSupportLibraries_jll"),
]

# Build the tarballs, and possibly a `build.jl` as well.
build_tarballs(ARGS, name, version, sources, script, platforms, products, dependencies
    ;
    julia_compat="1.10", preferred_gcc_version=v"9")

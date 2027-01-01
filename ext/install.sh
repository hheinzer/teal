#!/bin/bash
# Build the dependencies of teal in ext/install. Run with "clean" to remove them, or set
# NPROC to change the number of parallel jobs.
set -euo pipefail
cd "$(dirname "$0")"

prefix=$PWD/install
jobs=${NPROC:-$(nproc)}

missing() {
    [ ! -f "install/lib/lib$1.a" ]
}

# fetch <dir> <repo> <tag or commit>
fetch() {
    rm -rf "$1"
    git init -q "$1"
    git -C "$1" fetch -q --depth 1 "https://github.com/$2.git" "$3"
    git -C "$1" checkout -q FETCH_HEAD
}

# build <dir> [cmake options]
build() {
    cmake -S "$1" -B "$1/build" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_VERBOSE_MAKEFILE=OFF -DCMAKE_INSTALL_MESSAGE=NEVER \
        -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib "${@:2}"
    cmake --build "$1/build" --target install -j "$jobs"
}

if [ "${1:-}" = clean ]; then
    rm -rf gklib metis parmetis hdf5 install
    exit
fi

if missing GKlib; then
    fetch gklib KarypisLab/GKlib a4aeab508ee27ae102ce9b5fcc268615d07eb400
    build gklib
fi

# teal needs 64-bit integers and reals, "make config" writes them into metis.h
if missing metis; then
    fetch metis KarypisLab/METIS f86e4e1cd6f891a22676845f6f38a278b028919c
    make -C metis config i64=1 r64=1 prefix="$prefix" gklib_path="$prefix"
    build metis
fi

if missing parmetis; then
    fetch parmetis KarypisLab/ParMETIS fc99804e3f043dd951e37775e30db697444816b8
    build parmetis -DCMAKE_C_COMPILER=mpicc \
        -DGKLIB_PATH="$prefix" -DMETIS_PATH="$prefix"
fi

# keep this last, the Makefile only checks for libhdf5.a
if missing hdf5; then
    fetch hdf5 HDFGroup/hdf5 hdf5_1.14.6
    build hdf5 -DCMAKE_C_COMPILER=mpicc -DHDF5_ENABLE_PARALLEL=ON \
        -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF \
        -DHDF5_BUILD_TOOLS=OFF -DHDF5_BUILD_EXAMPLES=OFF \
        -DHDF5_BUILD_HL_LIB=OFF -DHDF5_BUILD_CPP_LIB=OFF -DHDF5_BUILD_FORTRAN=OFF \
        -DHDF5_ENABLE_Z_LIB_SUPPORT=OFF -DHDF5_ENABLE_SZIP_SUPPORT=OFF
fi

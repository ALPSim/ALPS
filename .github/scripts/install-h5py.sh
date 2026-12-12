#!/bin/sh
# Install h5py for the wheel tests in the cibuildwheel Linux containers.
#
# h5py can publish wheels for a new CPython some time after its release. Until
# it does, build it from source; pip still takes the wheel whenever there is
# one. The h5py source build needs HDF5 >= 1.10.7 (and not 1.12.0): it uses the
# HDF5 that before-all installs under /usr if that is new enough (musllinux),
# and otherwise (manylinux_2_28 ships 1.10.5) a pinned HDF5 built from source
# under /opt/hdf5, once per container. HDF5_DIR spares the h5py build
# pkg-config; an rpath lets the tests load the HDF5 under /opt/hdf5.
set -eu

python -m pip install h5py && exit 0

hdf5_version=1.14.6
hdf5_sha256=e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b
prefix=/opt/hdf5

# the version of the HDF5 headers under $1, as major*10000 + minor*100 + release
header_version() {
  [ -f "$1/include/H5public.h" ] || { echo 0; return; }
  awk '/#define H5_VERS_(MAJOR|MINOR|RELEASE)[ \t]/ { v[$2] = $3 }
       END { print v["H5_VERS_MAJOR"] * 10000 + v["H5_VERS_MINOR"] * 100 + v["H5_VERS_RELEASE"] }' \
    "$1/include/H5public.h"
}

system=$(header_version /usr)
if [ "$system" -ge 11007 ] && [ "$system" -ne 11200 ]; then
  hdf5_dir=/usr
  ldflags=
else
  hdf5_dir=$prefix
  ldflags="-Wl,-rpath,$prefix/lib"
  if [ ! -f "$prefix/include/H5public.h" ]; then
    echo "HDF5 under /usr is too old for h5py ($system); building HDF5 $hdf5_version under $prefix"
    work=$(mktemp -d)
    curl -fsSL -o "$work/hdf5.tar.gz" \
      "https://github.com/HDFGroup/hdf5/releases/download/hdf5_${hdf5_version}/hdf5-${hdf5_version}.tar.gz"
    echo "$hdf5_sha256  $work/hdf5.tar.gz" | sha256sum -c -
    tar -xzf "$work/hdf5.tar.gz" -C "$work"
    (
      cd "$work/hdf5-$hdf5_version"
      ./configure --prefix="$prefix" --enable-build-mode=production --disable-static \
        --disable-tests --disable-tools > "$work/configure.log" || { tail -50 "$work/configure.log"; exit 1; }
      make -j"$(nproc)" install > "$work/make.log" 2>&1 || { tail -50 "$work/make.log"; exit 1; }
    )
    rm -rf "$work"
  fi
fi

HDF5_DIR=$hdf5_dir LDFLAGS=$ldflags \
  python -m pip install --no-cache-dir --only-binary=:none: h5py
python -c 'import h5py; print("h5py", h5py.__version__, "HDF5", h5py.version.hdf5_version)'

#!/bin/bash
set -e
echo "updating packages dependencies"
sudo apt update && sudo apt install -y autoconf libtool build-essential gfortran automake pkg-config wget


echo "Downloading LIBXC packages from https://libxc.gitlab.io/download/"
wget -P "$HOME/Downloads" https://gitlab.com/libxc/libxc/-/archive/7.1.2/libxc-7.1.2.tar.bz2
tar -xjf "$HOME/Downloads/libxc-7.1.2.tar.bz2" -C "$HOME/Downloads"

echo "Downloading ELK Code version: 11.2.3 from https://sourceforge.net/projects/elk/files/elk-11.2.3.tgz"
wget https://sourceforge.net/projects/elk/files/elk-11.2.3.tgz/download -O "$HOME/Downloads/elk-11.2.3.tgz"
mkdir -p "$HOME/src/"
tar -xzvf "$HOME/Downloads/elk-11.2.3.tgz" -C "$HOME/src/"

echo " Setup Directories--------------------------"
mkdir -p "$HOME/src/libxc"
main_dir="$HOME/Downloads/libxc-7.1.2"
cd "$main_dir"

echo " Build and Configure Libxc--------------------------"
autoreconf -i
./configure --enable-static --disable-shared FC=gfortran --prefix=$HOME/src/libxc
make clean
make -j$(nproc)

echo " Check Essential Features--------------------------"
# Run check, but ignore Python pytest environment errors
make check || true

# Verify core static library files exist before proceeding
if [ ! -f "src/.libs/libxc.a" ] || [ ! -f "src/.libs/libxcf03.a" ]; then
    echo "Error: Essential Libxc static libraries were not created."
    exit 1
fi

make install
echo "libxc installed--------------------------"

echo ""
echo "Before installing elk"
echo "Do these changes in the make.inc"
echo "Uncomment these two lines in make.inc
      
      LIB_LIBXC = libxcf03.a libxc.a -lxc
      SRC_LIBXC = libxcf03.f90 libxcifc.f90
     "
echo "Uncomment this block
      # GNU Fortran compiler with OpenBLAS, LAPACK and FFTW
     "     
echo "Comment this block 
      # Intel MPI Fortran version 18 and later."
echo "Ctrl+C to cancel it if above step not done."
sleep 10
echo ""
echo " Integrate Libxc with Elk--------------------------"

# Copy library and module files directly to Elk source folder
cd "$HOME/src/libxc/lib"
cp libxc.a libxcf03.a ~/src/elk-11.2.3/src/
cp $HOME/src/libxc/include/*.mod ~/src/elk-11.2.3/src/



# in HPC --------------------
module load mpi/openmpi316-gnu930
module load openblas

echo " FOR HPC:
#and change the make.inc as 
#-------------------------------------------------------------------------------
# GNU Fortran compiler with OpenBLAS, LAPACK and FFTW.
F90 = /home/apps/openmpi316_gnu930/bin/mpif90
F90_OPTS = -Ofast -march=native -mtune=native -fopenmp -ffpe-summary=none -Wno-lto-type-mismatch
F90_LIB = -L/home/apps/openblas-lapack-ilp64_gcc930/lib -L/home/apps/fftw3310_gcc930_mpi_316/lib -lopenblas -lfftw3 -lfftw3f 
SRC_OBLAS =
#-------------------------------------------------------------------------------"
echo "do these above change run. CTRL +C to cancel"
sleep 20
# in HPC ----------------------

echo " Build and Install Elk"
echo "configure make.inc"
cd ~/src/elk-11.2.3/
make clean
make all

echo "Compiling eos and spacegroup"
cd "$HOME/src/elk-11.2.3/src/eos"        && make
cd "$HOME/src/elk-11.2.3/src/spacegroup" && make

#echo "executable binaries elk,eos,spacegroup added to the bin/."
#binary_dir="$HOME/src/elk-11.2.3/src"
#sudo rm -f /usr/local/bin/elk /usr/local/bin/eos /usr/local/bin/spacegroup
#sudo cp -r "$binary_dir/elk" "/usr/local/bin"
#sudo cp -r "$binary_dir/eos/eos" "/usr/local/bin"
#sudo cp -r "$binary_dir/spacegroup/spacegroup" "/usr/local/bin"


echo "adding the binaries to the user profile env. variables."
cat << 'EOF' >> ~/.bashrc
export PATH="$HOME/src/elk-11.2.3/src:$PATH"
export PATH="$HOME/src/elk-11.2.3/src/spacegroup:$PATH"
export PATH="$HOME/src/elk-11.2.3/src/eos:$PATH"
EOF
source ~/.bashrc
echo "elk installation finished successfully"

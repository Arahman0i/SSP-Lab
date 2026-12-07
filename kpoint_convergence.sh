#!/bin/bash
#PBS -N aln
#PBS -l nodes=1:ppn=4
#PBS -q long
#PBS -j oe
#PBS -V
#PBS -l walltime=2:00:00
cd $PBS_O_WORKDIR
cat $PBS_NODEFILE > ./pbsnodelist
CORES=`cat ./pbsnodelist|wc -l`
module load vasp6
source /opt/intel/oneapi/setvars.sh
# Dynamically assigned after CORES is calculated
BIN="mpirun -np $CORES vasp_std" 								


# Clean up any old summary files before starting
rm -f E-kpoints.txt

for k in 2 4 6 8 10 12
do
    # 1. Create and enter a clean subdirectory for this k-point mesh
    DIR="k_${k}"
    mkdir -p "$DIR"
    
    # 2. Copy your essential input files into the subdirectory
    cp INCAR POSCAR POTCAR "$DIR/"

    # 3. Generate the specific KPOINTS file inside that subdirectory
    cat > "$DIR/KPOINTS" << EOF
Automatic mesh
0
Gamma
$k $k $k
0 0 0
EOF

    echo "Running KPOINTS = $k x $k x $k..."
    
    # 4. Move into the directory to execute VASP safely
    cd "$DIR" || exit
    $BIN > out.txt
    
    # 5. Extract the energy from the fresh OUTCAR inside this folder
    E=$(grep "free energy  TOTEN =" OUTCAR | tail -1 | awk '{print $5}')
    
    # 6. Step back out to the main directory and save the result
    cd ..
    echo "$k $E" >> E-kpoints.txt
done

echo "Convergence test complete. Results saved in E-kpoints.txt:"
cat E-kpoints.txt

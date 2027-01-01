#!/bin/bash

submit() {
    local n=$1 ranks=$2 iters=$3
    sbatch -n $ranks -t 60:00 \
        -o "bin/taylor_green_vortex/tgv_${n}_${ranks}.out" \
        run/taylor_green_vortex/launch.sh $n $iters
}

# 128^3
submit 128  128 45000
submit 128  256 45000
submit 128  512 45000
submit 128 1024 45000

# 256^3
submit 256  128 4500
submit 256  256 4500
submit 256  512 4500
submit 256 1024 4500

# 512^3
submit 512  128 500
submit 512  256 500
submit 512  512 500
submit 512 1024 500

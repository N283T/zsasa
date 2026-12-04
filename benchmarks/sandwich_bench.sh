#!/bin/sh
# Exploratory timing of the experimental exact bitmask mode (--bitmask-exact)
# against the exact and the plain bitmask modes of the same binary, with the
# hyperfine settings of the zsasa-benchmarks manifests. Not the release-pinned
# harness: figures from here are for development, not for the manuscript.
#
# usage: sandwich_bench.sh <zsasa> <out_dir> [suite ...]
#   suites: ecoli human single traj (default: all)
set -eu

bin=$1
out=$2
shift 2
suites=${*:-"ecoli human single traj"}
mkdir -p "$out"

ECOLI=${ECOLI:-$HOME/pdb/afdb/UP000000625_83333_ECOLI_v6/pdb}
HUMAN=${HUMAN:-$HOME/pdb/afdb/UP000005640_9606_HUMAN_v6/pdb}
SINGLE=${SINGLE:-$HOME/ghq/github.com/N283T/zsasa-benchmarks/datasets/single-file-large-structure-mmcif}
MD=${MD:-$HOME/freesasa-zig/benchmarks/md_data}

mode_flag() {
  case $1 in
    exact) echo "" ;;
    bitmask) echo "--use-bitmask" ;;
    sandwich) echo "--bitmask-exact" ;;
  esac
}

# bench <name> <warmup> <command...>
bench() {
  name=$1
  warmup=$2
  shift 2
  hyperfine --warmup "$warmup" --runs 3 --prepare sync \
    --export-json "$out/$name.json" --command-name "$name" "$*"
}

for suite in $suites; do
  case $suite in
    ecoli)
      for threads in 1 4 8 10; do
        for mode in exact bitmask sandwich; do
          bench "ecoli-f32-$mode-t$threads" 3 \
            "$bin batch --quiet --threads=$threads --n-points=128 --precision=f32 --format=jsonl -o $out/ecoli.jsonl $(mode_flag $mode) $ECOLI"
        done
      done
      ;;
    human)
      for mode in exact bitmask sandwich; do
        bench "human-f32-$mode-t10" 3 \
          "$bin batch --quiet --threads=10 --n-points=128 --precision=f32 --format=jsonl -o $out/human.jsonl $(mode_flag $mode) $HUMAN"
      done
      ;;
    single)
      for file in "$SINGLE"/*.cif; do
        id=$(basename "$file" .cif)
        for threads in 1 10; do
          for mode in exact bitmask sandwich; do
            bench "single-$id-f32-$mode-t$threads" 1 \
              "$bin calc --threads=$threads --n-points=100 --precision=f32 $(mode_flag $mode) $file $out/single.json"
          done
        done
      done
      ;;
    traj)
      for system in 5wvo_C_analysis/5wvo_C_R1.xtc:5wvo_C_analysis/5wvo_C.pdb \
        6sup_A_analysis/6sup_A_R1.xtc:6sup_A_analysis/6sup_A.pdb \
        5vz0_A_protein/5vz0_A_prod_R1_fit.xtc:5vz0_A_protein/5vz0_A.pdb; do
        xtc=$MD/${system%%:*}
        top=$MD/${system##*:}
        id=$(basename "$top" .pdb)
        for mode in exact bitmask sandwich; do
          bench "traj-$id-f32-$mode-t10" 1 \
            "$bin traj $xtc $top --classifier=naccess --include-hydrogens --threads=10 --n-points=128 --precision=f32 -q -o $out/traj.csv $(mode_flag $mode)"
        done
      done
      ;;
  esac
done

#!/bin/sh
#
# ALF_OPERATOR_DUMP writes the operators a Hamiltonian sets up to operators.h5.
#
# Each parameter set runs three times from the same seeds: with the switch
# unset, set to 0 and set to 1. The dump only reads the operators, so the
# configuration left behind must be identical in all three, and only the last
# may leave an operators.h5. Its content is then checked against the stock
# model by check_operator_dump.py, which needs Python with numpy and h5py.
#
# As in delayed_vs_immediate.sh, an HDF5 build's confout_0.h5 is compared
# with h5diff. A build without HDF5 cannot write the dump; there the switch
# must print a notice and leave the chain alone, and the content check is
# reported as skipped. A missing tool is a skip (77), not a failure.
#
# Usage: operator_dump.sh <ALF.out> <source dir> <work dir>

set -eu

exe=$1
src=$2
work=$3
python=${PYTHON:-python3}

if [ ! -x "$exe" ]; then
   echo "SKIP: $exe not built"
   exit 77
fi

status=0
skipped=0

for model in plain_vanilla plain_vanilla_adiabatic hubbard_projector; do
   for arm in unset off on; do
      dir="$work/$model.$arm"
      rm -rf "$dir"
      mkdir -p "$dir"
      cp "$src/parameters_$model" "$dir/parameters"
      cp "$src/seeds" "$dir/seeds"
      case "$arm" in
         unset) unset ALF_OPERATOR_DUMP || true ;;
         off)   ALF_OPERATOR_DUMP=0 ; export ALF_OPERATOR_DUMP ;;
         on)    ALF_OPERATOR_DUMP=1 ; export ALF_OPERATOR_DUMP ;;
      esac
      ( cd "$dir" && "$exe" > run.log 2>&1 ) || {
         echo "FAIL: $model/$arm did not run; tail of $dir/run.log:"
         tail -20 "$dir/run.log"
         status=1
      }
   done
   unset ALF_OPERATOR_DUMP || true

   for arm in unset off; do
      if [ -e "$work/$model.$arm/operators.h5" ]; then
         echo "FAIL: $model: operators.h5 written with the switch $arm"
         status=1
      fi
   done

   conf=confout_0
   if [ ! -f "$work/$model.unset/$conf" ] && [ -f "$work/$model.unset/$conf.h5" ]; then
      conf=confout_0.h5
   fi
   for arm in off on; do
      a="$work/$model.unset/$conf"
      b="$work/$model.$arm/$conf"
      if [ ! -f "$a" ] || [ ! -f "$b" ]; then
         echo "FAIL: $model: no $conf to compare for $arm"
         status=1
         continue
      fi
      case "$conf" in
         *.h5)
            if ! command -v h5diff > /dev/null 2>&1; then
               echo "SKIP: $model: h5diff not found, cannot compare HDF5 configurations"
               skipped=1
               continue
            fi
            if h5diff "$a" "$b" > "$work/$model.$arm.h5diff.log" 2>&1; then same=0; else same=1; fi
            ;;
         *)
            if cmp -s "$a" "$b"; then same=0; else same=1; fi
            ;;
      esac
      if [ "$same" -eq 0 ]; then
         echo "PASS: $model: $conf identical with the switch unset and $arm"
      else
         echo "FAIL: $model: $conf differs between the switch unset and $arm"
         status=1
      fi
   done

   on="$work/$model.on"
   if [ "$conf" = confout_0 ]; then
      if [ -e "$on/operators.h5" ]; then
         echo "FAIL: $model: operators.h5 written by a build without HDF5"
         status=1
      elif grep -q "ALF_OPERATOR_DUMP is set, but this build has no HDF5" "$on/run.log"; then
         echo "SKIP: $model: build without HDF5, dump content not checked"
         skipped=1
      else
         echo "FAIL: $model: no notice that the dump needs HDF5"
         status=1
      fi
      continue
   fi
   if [ ! -f "$on/operators.h5" ]; then
      echo "FAIL: $model: no operators.h5 with the switch on"
      status=1
      continue
   fi
   if ! "$python" -c "import h5py, numpy" > /dev/null 2>&1; then
      echo "SKIP: $model: $python cannot import h5py and numpy, dump content not checked"
      skipped=1
      continue
   fi
   "$python" "$src/check_operator_dump.py" "$model" "$on/operators.h5" || status=1
done

# A failure anywhere outranks a skip; a skip alone is reported as one (77).
if [ "$status" -eq 0 ] && [ "$skipped" -ne 0 ]; then
   exit 77
fi
exit $status

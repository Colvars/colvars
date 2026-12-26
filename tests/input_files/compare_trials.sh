#!/bin/bash
# Repeat a test with trial evaluations at perturbed coordinates before and after each frame:
# they must not change any output file of the normal run
# Usage: compare_trials.sh <directory> <test|test.restart> [options of run_colvars_test]

dir=$1
name=$2
shift 2

# Output prefix of the normal run
out=${name/#test/test_out}
if [ ! -f ${dir}/${out}.colvars.traj ] ; then
  echo "Error: no output from the normal run in ${dir}" >& 2
  exit 1
fi

trials=${dir}/trials_${name}
mkdir -p ${trials}
rm -f ${trials}/*
./run_colvars_test --configuration_file ${dir}/${name}.in --trajectory_file trajectory.xyz \
  --output_prefix ${trials}/${out} --force --trial_evaluations 2 "$@" || exit 1

status=0
for f in ${dir}/${out}* ; do
  # Skip backups from earlier runs and the results of compare_test.sh
  case $f in *.BAK|*.old|*.diff) continue ;; esac
  # Skip the results of a second run, started from the state file of this one
  if [ ${name} = test ] && [[ $f == ${dir}/test_out.restart.* ]] ; then continue ; fi
  cmp $f ${trials}/$(basename $f) || status=1
done
exit $status

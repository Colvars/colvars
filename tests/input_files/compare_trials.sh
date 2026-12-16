#!/bin/bash
# Repeat a test with trial evaluations at perturbed coordinates before each frame:
# they must not change any output file of the normal run (test_out.*)

dir=$1
if [ ! -f ${dir}/test_out.colvars.traj ] ; then
  echo "Error: no output from the normal run in ${dir}" >& 2
  exit 1
fi

mkdir -p ${dir}/trials
rm -f ${dir}/trials/*
./run_colvars_test --configuration_file ${dir}/test.in --trajectory_file trajectory.xyz \
  --output_prefix ${dir}/trials/test_out --force --trial_evaluations 2 || exit 1

status=0
for f in ${dir}/test_out* ; do
  # Skip backups from earlier runs and the results of compare_test.sh
  case $f in *.BAK|*.old|*.diff) continue ;; esac
  cmp $f ${dir}/trials/$(basename $f) || status=1
done
exit $status

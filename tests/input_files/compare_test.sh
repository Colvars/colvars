#!/bin/bash
# -*- sh-basic-offset: 2; sh-indentation: 2; -*-

TPUT_RED='true'
TPUT_GREEN='true'
TPUT_YELLOW='true'
TPUT_BLUE='true'
TPUT_CLEAR='true'
if hash tput >& /dev/null && [ -z "${GITHUB_ACTION}" ] ; then
  TPUT_RED='tput setaf 1'
  TPUT_GREEN='tput setaf 2'
  TPUT_YELLOW='tput setaf 3'
  TPUT_BLUE='tput setaf 4'
  TPUT_CLEAR='tput sgr 0'
fi

# Comparison tool built together with the tests; CTest sets this variable
if [ ! -x "${COLVARS_CVCOMPARE}" ] ; then
  echo "Error: set COLVARS_CVCOMPARE to the path of the cvcompare executable (now \"${COLVARS_CVCOMPARE}\")." >&2
  exit 1
fi

dir=$1

if [ -f ${dir}/disabled ] ; then
  echo "Directory ${dir} skipped."
  exit 0
fi

if [ -f ${dir}/skip_test.sh ]; then
  bash ${dir}/skip_test.sh
  if [ $? -eq 0 ]; then
    echo "Directory ${dir} skipped."
    exit 0
  fi
fi

echo -e "Entering $(${TPUT_BLUE})${dir}$(${TPUT_CLEAR}) ..."
cd $dir

if [ ! -d AutoDiff ] ; then
  echo "$(${TPUT_RED})Error:$(${TPUT_CLEAR}) directory ${dir} does not have reference outputs in AutoDiff/ (see generate_ref.sh)."
  exit 1
fi

# By default, match only the trajectory file and force files (the end products)
COMPARE_PATTERNS=("*.colvars.traj" "*.forces.xyz")
# A test may list additional glob patterns (one per line) in a file named compare_extra, for features
# whose results are found only in other output files (e.g. histograms, PMFs)
if [ -f compare_extra ] ; then
  while read -r pattern ; do
    # Git may check out this file with CRLF line endings on Windows
    pattern="${pattern%$'\r'}"
    if [ -z "${pattern}" ] || [[ "${pattern}" == \#* ]] ; then
      continue
    fi
    if ! compgen -G "AutoDiff/${pattern}" > /dev/null ; then
      echo "$(${TPUT_RED})Error:$(${TPUT_CLEAR}) pattern \"${pattern}\" in compare_extra matches no file in AutoDiff/"
      exit 1
    fi
    COMPARE_PATTERNS+=("${pattern}")
  done < compare_extra
fi

# Every run writes a trajectory file and a force file, which must both have a reference
REQUIRED_FILES=()
if [ -f test.in ] ; then
  REQUIRED_FILES+=(test_out.colvars.traj test_out.forces.xyz)
fi
if [ -f test.restart.in ] ; then
  REQUIRED_FILES+=(test_out.restart.colvars.traj test_out.restart.forces.xyz)
fi
for base in "${REQUIRED_FILES[@]}" ; do
  if [ ! -f "AutoDiff/${base}" ] ; then
    echo "$(${TPUT_RED})Error:$(${TPUT_CLEAR}) reference file ${dir}/AutoDiff/${base} is missing (see generate_ref.sh)."
    exit 1
  fi
done

matches_compare_patterns() {
  local pattern
  for pattern in "${COMPARE_PATTERNS[@]}" ; do
    if [[ $1 == ${pattern} ]] ; then
      return 0
    fi
  done
  return 1
}

SUCCESS=1
NUM_COMPARED=0
for f in "AutoDiff"/*
do
  base=`basename $f`
  if ! matches_compare_patterns "$base"
  then
    echo "Skip file $base"
    continue
  fi
  echo "Compare file $base"
  NUM_COMPARED=$((NUM_COMPARED + 1))
  if ! "${COLVARS_CVCOMPARE}" "$f" "$base" > "$base.diff" 2>&1
  then
    echo -e "\n*** Failure for file $(${TPUT_RED})$base$(${TPUT_CLEAR}): see `pwd`/$base.diff "
    cat "$base.diff"
    SUCCESS=0
  fi
done

if [ $NUM_COMPARED -eq 0 ] ; then
  echo "$(${TPUT_RED})Error:$(${TPUT_CLEAR}) no files were compared in directory ${dir}."
  exit 1
fi

if [ $SUCCESS -eq 1 ]
then
  echo "$(${TPUT_GREEN})Succeeded.$(${TPUT_CLEAR})"
  exit 0
else
  echo "$(${TPUT_RED})Failed.$(${TPUT_CLEAR})"
  exit 1
fi

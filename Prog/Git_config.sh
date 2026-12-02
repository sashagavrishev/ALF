#!/bin/sh
if git status  > /dev/null 2>&1
then 
  echo "#define GIT" > git.h
  # Hamiltonians linked in from outside the repository are untracked, so neither the
  # commit nor -dirty sees an edit to them: stamp their content's hash too.
  ham=$(cat Hamiltonians/Hamiltonian_*_smod.F90 2>/dev/null | git hash-object --stdin | cut -c1-7)
  commit="$(git log -1 --format=%h)-h${ham}"
  if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    echo "#define GIT_COMMIT_HASH \"${commit}-dirty\"" >> git.h
  else
    echo "#define GIT_COMMIT_HASH \"${commit}\"" >> git.h
  fi
  echo "#define GIT_BRANCH \"$(git rev-parse --abbrev-ref HEAD)\"" >> git.h
  git status | sed 's|"|""|g' | sed 's|^|write(50,*) "|' | sed 's|$|"|' > git_status.h
else
  echo "" > git.h
  echo "" > git_status.h
fi

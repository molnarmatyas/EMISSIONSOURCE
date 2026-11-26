#!/usr/bin/env bash
# Print the energy tag and direct-fit high-statistics flag from the active C++ configuration.
cd -- "$(dirname -- "$0")/.." || exit 1
exec root -n -l -b -q -e '#include "header_for_all_emissionsource.h"' -e '
  for (int i = 0; i < NENERGIES; ++i)
    std::cout << energies[i] << " " << (i < NENERGIES_highstat) << std::endl;'

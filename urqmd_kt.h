#ifndef URQMD_KT_H
#define URQMD_KT_H
#include "header_for_all_emissionsource.h"
#include <TFile.h>
#include <TParameter.h>
#include <iostream>

inline int kTBinNum(double kt)
{
  if (!std::isfinite(kt) || kt < ktbins[0] || kt > ktbins[NKT]) return -1;
  // Both outer edges are accepted. An exact interior edge belongs to the lower bin.
  int bin = 0;
  while (kt > ktbins[bin + 1]) ++bin;
  return bin;
}

inline void writeSourceKtRange()
{
  TParameter<double>("source_kt_min", ktbins[0]).Write();
  TParameter<double>("source_kt_max", ktbins[NKT]).Write();
}

inline bool checkSourceKtRange(TFile& input)
{
  auto* low = input.Get<TParameter<double>>("source_kt_min");
  auto* high = input.Get<TParameter<double>>("source_kt_max");
  if (low && high && low->GetVal() == ktbins[0] && high->GetVal() == ktbins[NKT]) return true;
  std::cerr << input.GetName() << " lacks matching source_kt_min/source_kt_max for ["
            << ktbins[0] << ", " << ktbins[NKT] << "] GeV/c. Rerun pairsource_urqmd "
            << "from the particle tree and regenerate dependent outputs.\n";
  return false;
}
#endif

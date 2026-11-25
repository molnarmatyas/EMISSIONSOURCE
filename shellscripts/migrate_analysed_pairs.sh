#!/usr/bin/env bash
# Run between analysis jobs. Usage: migrate_analysed_pairs.sh [--apply] [analysed-directory]
set -eu
apply=false
if [[ ${1-} == --apply ]]; then apply=true; shift; fi
if (( $# > 1 )) || [[ ${1-} == -* ]]; then echo "Usage: $0 [--apply] [analysed-directory]" >&2; exit 2; fi
cd -- "${1:-analysed}"
command -v root >/dev/null || { echo "Load ROOT before running this script." >&2; exit 1; }
shopt -s nullglob

check_pair() {
  PAIR_SRC="$1" PAIR_DST="$2" root -n -l -b -q -e '
    auto pairs = [](TFile& f) {
      auto *t = f.Get<TTree>("pairTree");
      if (!t || f.IsZombie() || f.TestBit(TFile::kRecovered)) gSystem->Exit(1);
      for (auto branch : {"ievent","ich","iKT","rho","rhoout","rhoside","rholong"})
        if (!t->GetBranch(branch)) gSystem->Exit(1);
      return t;
    };
    TFile f(gSystem->Getenv("PAIR_SRC"), "READ");
    if (!pairs(f)->GetBranch("rho_osl_signs")) gSystem->Exit(1);
    auto *events = f.Get<TParameter<Long64_t>>("source_events");
    auto *lo = f.Get<TParameter<double>>("source_kt_min"), *hi = f.Get<TParameter<double>>("source_kt_max");
    auto *e = f.Get<TNamed>("source_energy"), *c = f.Get<TNamed>("source_centrality");
    auto *q = f.Get<TParameter<int>>("source_qlcms_cut"), *ch = f.Get<TParameter<int>>("source_charge_mode");
    if (!events || events->GetVal()<=0 || !lo || !hi || lo->GetVal()!=0.175 || hi->GetVal()!=0.675 || !e || !c || !q || !ch) gSystem->Exit(1);
    const char *cuts[] = {"","_strictqLCMS","_looseqLCMS"}, *charges[] = {"","_pos","_neg"};
    if (q->GetVal()<0 || q->GetVal()>2 || ch->GetVal()<0 || ch->GetVal()>2) gSystem->Exit(1);
    TString expected = Form("UrQMD_3d_source_%scent_all_%s%s%s_FFT.root", c->GetTitle(), e->GetTitle(), cuts[q->GetVal()], charges[ch->GetVal()]);
    if (expected != f.GetName()) gSystem->Exit(1);
    if (*gSystem->Getenv("PAIR_DST")) {
      TFile old(gSystem->Getenv("PAIR_DST"), "READ");
      auto *t = pairs(old);
      if (t->GetBranch("rho_osl_signs")) gSystem->Exit(2);
      auto *n = old.Get<TParameter<Long64_t>>("source_events");
      if (n && n->GetVal()!=events->GetVal()) gSystem->Exit(2);
      // Early unsigned trees only have the ordered, zero-based event index.
      if (t->GetEntries() && (t->GetBranch("ievent")->GetEntry(t->GetEntries()-1)<=0 ||
          t->GetLeaf("ievent")->GetValue()>=events->GetVal())) gSystem->Exit(2);
    }
    gSystem->Exit(0);
  ' >/dev/null
}

count=0 skipped=0
for src in UrQMD_3d_source_*cent_all_*_FFT.root; do
  [[ ${src##*cent_all_} =~ ^[[:alnum:]]+(_(strict|loose)qLCMS)?(_(pos|neg))?_FFT\.root$ ]] || continue
  dst=${src%_FFT.root}.root
  if [[ -L $src || ! -f $src || -L $dst || ( -e $dst && ! -f $dst ) ]]; then
    echo "SKIP $src (expected regular files)" >&2
    skipped=1; continue
  fi
  old= action=RENAME
  if [[ -e $dst ]]; then old=$dst; action=REPLACE; fi
  if ! check_pair "$src" "$old"; then
    echo "SKIP $src (check kT bounds, selection, event counts and whether $dst is already signed)" >&2
    skipped=1; continue
  fi
  printf '%s  %s -> %s\n' "$action" "$src" "$dst"
  if "$apply"; then mv -fT -- "$src" "$dst"; fi
  ((count+=1))
done
if "$apply"; then echo "Migrated $count pair trees."; else echo "Dry run: $count pair trees eligible. Use --apply to migrate."; fi
exit "$skipped"

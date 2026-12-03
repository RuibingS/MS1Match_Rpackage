// [[Rcpp::depends(Rcpp)]]
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <limits>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <numeric>

#include "utils_annotation.h"
#include "utils_sort.h"
#include "utils_check.h"
#include "utils_isotope.h"

using namespace Rcpp;

// ──  internal helpers ───────────────────────────────────────────────────

// trim whitespace
static inline std::string trim(const std::string& s) {
  size_t start = s.find_first_not_of(" \t\r\n");
  if (start == std::string::npos) return "";
  size_t end = s.find_last_not_of(" \t\r\n");
  return s.substr(start, end - start + 1);
}

static inline std::string tolower_copy(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  return s;
}

// OR-condition tolerance: max(abs_Da, mz * ppm * 1e-6)
static inline double mz_tol_mix(double mz, double mz_threshold, double ppm) {
  return std::max(mz_threshold, mz * ppm * 1e-6);
}

struct KeyHash {
  std::size_t operator()(const std::string& s) const noexcept {
    return std::hash<std::string>{}(s);
  }
};

// Adduct match confidence tier from ppm error
static inline std::string ppm_to_tier(double ppm_err) {
  if (ppm_err <= 5.0)  return "Level1_Confirmed";
  if (ppm_err <= 10.0) return "Level2_Probable";
  if (ppm_err <= 20.0) return "Level3_Tentative";
  return "Level4_Questionable";   // 20-30 ppm; >30 rejected before this is called
}

// Pairwise neutral-loss annotation on a mz-sorted feature set
// Helper: extract the global numeric iso group index from a label string
// Handles both in-group labels ("[grpN_k][M...]") and global labels ("[k][M...]")
static std::string extract_iso_gidx(const std::string& lbl) {
  size_t b1 = lbl.find('[');
  size_t e1 = lbl.find(']');
  if (b1 == std::string::npos || e1 == std::string::npos) return "";
  std::string inner = lbl.substr(b1 + 1, e1 - b1 - 1);
  // Strip "grpN_" prefix: "grp9_447" to "447"
  size_t us = inner.rfind('_');
  if (us != std::string::npos) {
    // Only strip if the part before '_' starts with "grp"
    std::string prefix = inner.substr(0, us);
    if (prefix.size() >= 3 &&
        prefix[0] == 'g' && prefix[1] == 'r' && prefix[2] == 'p')
      return inner.substr(us + 1);
  }
  return inner;
}

// Helper: return true if an iso label string
static bool iso_label_is_satellite(const std::string& lbl) {
  if (lbl.empty()) return false;
  // Strip _exp suffix for parsing
  std::string l = lbl;
  size_t ep = l.find("_exp");
  if (ep != std::string::npos) l = l.substr(0, ep);
  size_t e1 = l.find(']');
  if (e1 == std::string::npos) return false;
  size_t b2 = l.find('[', e1 + 1);
  if (b2 == std::string::npos) return false;
  std::string ion = l.substr(b2 + 1);  // e.g. "M+1]2+" or "M]+"
  return (ion.size() >= 2 && ion[0] == 'M' && ion[1] == '+');
}

// ── Charge helpers for neutral-loss matching ─────────────────────────────
// A neutral loss of mass L moves a z-charged ion by L / z on the m/z axis, so
// the loss is compared as z x (m/z parent - m/z product). z is taken from the
// isotope pattern when available (most reliable), else from the adduct
// annotation; 0 = unknown.

// "[17][M+1]2+" -> 2, "[17][M]+" -> 1, "" -> 0
static int charge_from_iso(const std::string& lbl) {
  if (lbl.empty()) return 0;
  std::string l = lbl;
  size_t ep = l.find("_exp");
  if (ep != std::string::npos) l = l.substr(0, ep);
  size_t e = l.rfind(']');
  if (e == std::string::npos || e + 1 >= l.size()) return 0;
  std::string tail = l.substr(e + 1);                 // "2+" or "+"
  size_t k = 0; while (k < tail.size() && std::isdigit(static_cast<unsigned char>(tail[k]))) ++k;
  if (k == tail.size() || (tail[k] != '+' && tail[k] != '-')) return 0;
  return k == 0 ? 1 : std::stoi(tail.substr(0, k));
}

// "[3M+H+K]2+ 152.04; [2M+Na]+ 152.04" -> 0 (ambiguous), "[M+H]+ 274.1" -> 1
static int charge_from_adduct(const std::string& s) {
  if (s.empty()) return 0;
  int z = 0;
  std::stringstream ss(s); std::string item;
  while (std::getline(ss, item, ';')) {
    size_t b = item.find('['), e = item.find(']', b == std::string::npos ? 0 : b);
    if (b == std::string::npos || e == std::string::npos) continue;
    size_t k = e + 1, d0 = k;
    while (k < item.size() && std::isdigit(static_cast<unsigned char>(item[k]))) ++k;
    if (k >= item.size() || (item[k] != '+' && item[k] != '-')) continue;
    int zi = (k == d0) ? 1 : std::stoi(item.substr(d0, k - d0));
    if (z == 0) z = zi; else if (z != zi) return 0;   // conflicting annotations
  }
  return z;
}

static int ion_charge(const std::string& iso_lbl, const std::string& adduct) {
  int z = charge_from_iso(iso_lbl);
  return z > 0 ? z : charge_from_adduct(adduct);
}


static bool nl_is_charge_scaled(const std::string& name) {
  return name.find('/') != std::string::npos;
}

static std::vector<std::string> run_nl(
    const Rcpp::NumericVector&   mz_s,
    const Rcpp::NumericVector&   rt_s,
    const Rcpp::CharacterVector& fn_s,
    const Rcpp::NumericVector&   nl_mass,
    const Rcpp::CharacterVector& nl_name,
    const Rcpp::CharacterVector& nl_pos,
    const Rcpp::CharacterVector& nl_neg,
    const std::string& polarity,
    double mz_threshold,
    double nl_ppm,
    double rt_threshold,
    const std::vector<std::string>& iso_labels = std::vector<std::string>(),
    const std::vector<int>& z = std::vector<int>())   // charge per feature, 0 = unknown

{
  int n = mz_s.size();
  std::vector<std::string> out(n, "");
  for (int i = 0; i < n; ++i) {
    std::vector<std::string> hits;
    for (int j = i + 1; j < n; ++j) {
      if (!iso_labels.empty() && (int)iso_labels.size() > j &&
          iso_label_is_satellite(iso_labels[j]))
        continue;

      if (!Rcpp::NumericVector::is_na(rt_s[i]) &&
          !Rcpp::NumericVector::is_na(rt_s[j])) {
          if (std::fabs(rt_s[i] - rt_s[j]) > rt_threshold) continue;
      }
      // charge: parent j and product i must carry the same charge; the loss
      // mass is zc x delta m/z, and the m/z tolerance scales by zc as well
      int zj = ((int)z.size() > j) ? z[j] : 0;
      int zi = ((int)z.size() > i) ? z[i] : 0;
      if (zj > 0 && zi > 0 && zj != zi) continue;
      int zc = zj > 0 ? zj : (zi > 0 ? zi : 1);
      double diff = (mz_s[j] - mz_s[i]) * zc;
      for (int k = 0; k < nl_mass.size(); ++k) {
        bool pol_ok = (polarity == "pos")
        ? (Rcpp::as<std::string>(nl_pos[k]) == "+")
          : (Rcpp::as<std::string>(nl_neg[k]) == "+");
        if (!pol_ok) continue;
        if (nl_is_charge_scaled(Rcpp::as<std::string>(nl_name[k]))) continue;
        // OR-tolerance on the PARENT m/z (heavier feature j; MS1 pair,
        // not an MS2 precursor): max(mz_threshold Da, mz_j x nl_ppm), x zc
        double tol = mz_tol_mix(mz_s[j], mz_threshold, nl_ppm) * zc;
        if (std::fabs(diff - nl_mass[k]) <= tol)
          hits.push_back("<- " + Rcpp::as<std::string>(nl_name[k]) +
            " (" + Rcpp::as<std::string>(fn_s[j]) + ")");
      }
    }
    out[i] = join_annotations(hits);
  }
  return out;
}

// build a polarity-filtered table
static void build_adduct_table(
    const Rcpp::DataFrame& adducts_df,
    const std::string& polarity,
    std::vector<std::string>& filtered_ions,
    std::vector<std::string>& filtered_formulas)
{
  Rcpp::CharacterVector adduct_ions = adducts_df["Ion.name"];
  Rcpp::CharacterVector adduct_pol  = adducts_df["Ion.polarity"];
  Rcpp::CharacterVector adduct_mass = adducts_df["Ion.mass"];

  std::unordered_set<std::string, KeyHash> seen;
  for (int i = 0; i < adduct_ions.size(); ++i) {
    std::string pol = tolower_copy(Rcpp::as<std::string>(adduct_pol[i]));
    if      (pol == "positive" || pol == "+" || pol == "pos") pol = "pos";
    else if (pol == "negative" || pol == "-" || pol == "neg") pol = "neg";
    if (pol != polarity) continue;

    std::string ion  = Rcpp::as<std::string>(adduct_ions[i]);
    std::string mass = Rcpp::as<std::string>(adduct_mass[i]);
    if (seen.insert(ion + "||" + mass).second) {
      filtered_ions.push_back(ion);
      filtered_formulas.push_back(mass);
    }
  }
}


// ═══════════════════════════════════════════════════════════════════════════
// Function 1 — Phase 1: global isotope run + per-group annotation
// ═══════════════════════════════════════════════════════════════════════════

// [[Rcpp::export]]
Rcpp::List annotate_librarymatch_phase1_cpp(
    Rcpp::List      library_matches,
    Rcpp::DataFrame FT,           // full FT
    Rcpp::DataFrame adducts_df,
    Rcpp::DataFrame neutral_loss_table,
    std::string     polarity,
    double mz_threshold    = 0.005,
    double ppm             = 30,
    double pi_ppm          = 10,
    double nl_ppm          = 5,
    double iso_ppm         = 5.0,
    double rt_threshold    = 3.0,
    double pi_rt_threshold  = 30.0,
    double rt_exp_threshold = 5.0,
    double iso_threshold   = 1.003355,
    int    max_charge    = 3,
    int    max_isotope   = 4,
    double mzabs         = 0.002,
    double ppm_exp       = 5.0,
    bool   nl_expansion  = false,   //  Phase2_NLExpansion off by default
    double nl_mda        = 0.002)
{

  // ── normalise polarity ────────────────────────────────────────────────────
  polarity = tolower_copy(polarity);
  if      (polarity == "positive" || polarity == "+" || polarity == "pos") polarity = "pos";
  else if (polarity == "negative" || polarity == "-" || polarity == "neg") polarity = "neg";

  // ── adduct table ──────────────────────────────────────────────────────────
  std::vector<std::string> filtered_ions, filtered_formulas;
  build_adduct_table(adducts_df, polarity, filtered_ions, filtered_formulas);

  // ── neutral loss table ────────────────────────────────────────────────────
  Rcpp::NumericVector   nl_mass = neutral_loss_table["Accurate.Mass"];
  Rcpp::CharacterVector nl_name = neutral_loss_table.containsElementNamed("Formula")
    ? (Rcpp::CharacterVector)neutral_loss_table["Formula"]
  : (Rcpp::CharacterVector)neutral_loss_table["Neutral.Loss"];
  Rcpp::CharacterVector nl_pos  = neutral_loss_table["Pos"];
  Rcpp::CharacterVector nl_neg  = neutral_loss_table["Neg"];

  // ── GLOBAL ISOTOPE RUN ───────────────────────────────────────────────────
  std::unordered_map<std::string, std::string, KeyHash> iso_label_map;
  // all_feat_map: feature_name to {mz, rt, intensity}
  struct FeatCoord { double mz, rt, intensity; };
  std::unordered_map<std::string, FeatCoord, KeyHash> all_feat_map;
  {
    std::unordered_map<std::string, int, KeyHash> feat_index;
    std::vector<std::string> all_fn;
    std::vector<double>      all_mz, all_rt, all_int;

    // Intensity used by the isotope ratio check
    auto add_feature = [&](const std::string& nm, double mz, double rt, double inten) {
      std::string nm_t = trim(nm);
      auto it = feat_index.find(nm_t);
      if (it == feat_index.end()) {
        feat_index[nm_t] = (int)all_fn.size();
        all_fn.push_back(nm_t);
        all_mz.push_back(mz);
        all_rt.push_back(rt);
        all_int.push_back(inten);
      } else if (!std::isfinite(all_int[it->second]) && std::isfinite(inten)) {
        all_int[it->second] = inten;
      }
    };

    // (a) features in FT (mz / rt / intensity)
    if (FT.nrows() > 0 && FT.containsElementNamed("feature_name")) {
      Rcpp::CharacterVector pfn = FT["feature_name"];
      auto get_col = [&](const char* a, const char* b,
                         const char* c) -> Rcpp::NumericVector {
                           if (FT.containsElementNamed(a)) return FT[a];
                           if (FT.containsElementNamed(b)) return FT[b];
                           if (FT.containsElementNamed(c)) return FT[c];
                           return Rcpp::NumericVector(pfn.size(), NA_REAL);
                         };
      Rcpp::NumericVector pmz = get_col("mzmed", "mz",    "m/z");
      Rcpp::NumericVector prt = get_col("rtmed", "rt",    "retention_time");
      bool has_int = false;
      Rcpp::NumericVector pin = [&]() -> Rcpp::NumericVector {
        for (const char* nm : {"intensity_median","intensity_mean","median_intensity",
             "intensity","maxo","into","intb","maxInt","intf"}) {
          if (FT.containsElementNamed(nm)) { has_int = true; return FT[nm]; }
        }
        return Rcpp::NumericVector(pfn.size(), NA_REAL);
      }();
      if (!has_int)
        Rcpp::warning("FT has no intensity column (intensity_median, intensity_mean, "
                      "intensity, maxo, into, ...). The isotope intensity-ratio check "
                      "is skipped for features outside the library matches.");
      for (int k = 0; k < pfn.size(); ++k)
        add_feature(trim(Rcpp::as<std::string>(pfn[k])),
                    pmz[k], prt[k], pin[k]);
    }

    // (b) library-match features: fill features absent from FT, and fill a
    //     missing FT intensity with the library-match intensity
    for (int g = 0; g < library_matches.size(); ++g) {
      Rcpp::List grp = library_matches[g];
      if (!grp.containsElementNamed("Matched_features_to_peaks")) continue;
      Rcpp::CharacterVector fn_g = grp["Matched_features_to_peaks"];
      Rcpp::NumericVector   mz_g = grp.containsElementNamed("Matched_features_mz")
        ? (Rcpp::NumericVector)grp["Matched_features_mz"] : Rcpp::NumericVector();
      Rcpp::NumericVector   rt_g = grp.containsElementNamed("Matched_features_rt")
        ? (Rcpp::NumericVector)grp["Matched_features_rt"]
      : Rcpp::NumericVector(mz_g.size(), NA_REAL);
      Rcpp::NumericVector   in_g = grp.containsElementNamed("Matched_features_int")
        ? (Rcpp::NumericVector)grp["Matched_features_int"]
      : Rcpp::NumericVector(mz_g.size(), NA_REAL);
      for (int k = 0; k < fn_g.size(); ++k)
        add_feature(trim(Rcpp::as<std::string>(fn_g[k])),
                    k < mz_g.size() ? (double)mz_g[k] : NA_REAL,
                        k < rt_g.size() ? (double)rt_g[k] : NA_REAL,
                            k < in_g.size() ? (double)in_g[k] : NA_REAL);
    }

    if (!all_fn.empty()) {
      int iso_idx = 1;
      Rcpp::CharacterVector fn_r(all_fn.begin(), all_fn.end());
      Rcpp::NumericVector   mz_r(all_mz.begin(), all_mz.end());
      Rcpp::NumericVector   rt_r(all_rt.begin(), all_rt.end());
      Rcpp::NumericVector   in_r(all_int.begin(), all_int.end());
      Rcpp::CharacterVector iso_global = Check_Iso_Charge(
        fn_r, mz_r, rt_r, in_r,
        iso_threshold, max_charge, max_isotope,
        iso_idx, iso_ppm, mzabs, rt_threshold);
      for (size_t k = 0; k < all_fn.size(); ++k) {
        iso_label_map[all_fn[k]] = Rcpp::as<std::string>(iso_global[k]);
        all_feat_map[all_fn[k]]  = {all_mz[k], all_rt[k], all_int[k]};
      }
    }
  }

  // ── ISO groups by the single global run ───────────

  struct IsoPoolFeat {
    std::string fn, label;
    double mz, rt, intensity;
  };
  std::unordered_map<std::string, std::vector<IsoPoolFeat>, KeyHash> iso_group_map;
  {
    for (auto& kv : iso_label_map) {
      const std::string& lbl = kv.second;
      if (lbl.empty()) continue;
      size_t b1 = lbl.find('[');
      size_t e1 = lbl.find(']');
      if (b1 == std::string::npos || e1 == std::string::npos) continue;
      std::string grp_idx = lbl.substr(b1 + 1, e1 - b1 - 1);
      auto ait = all_feat_map.find(kv.first);
      double fmz    = (ait != all_feat_map.end()) ? ait->second.mz        : NA_REAL;
      double frt    = (ait != all_feat_map.end()) ? ait->second.rt        : NA_REAL;
      double finten = (ait != all_feat_map.end()) ? ait->second.intensity : NA_REAL;
      iso_group_map[grp_idx].push_back({kv.first, lbl, fmz, frt, finten});
    }
  }

  // ── Phase 1 per-group annotation loop ────────────────────────────────────
  std::vector<Rcpp::List> rows;
  rows.reserve(library_matches.size() * 6);

  // confirmed_M output for Phase 2
  std::vector<double>      cm_M;
  std::vector<std::string> cm_name, cm_lib, cm_phase1_features;
  std::vector<double>      cm_ref_rt;
  // All feature in Phase 1 — Phase 2 can skip them
  std::unordered_set<std::string, KeyHash> phase1_fn_set;
  std::vector<std::string>                 phase1_fn_vec;
  std::unordered_map<std::string, int, KeyHash> cm_found; // key = "M_rtXXX" per RT cluster


  // Library-group membership and context, for the isotope expansion below.
  struct LibGrpInfo { std::string compound_name; double M, match_sc, inner_cos, outer_cos; };
  std::unordered_map<std::string, std::unordered_set<std::string, KeyHash>, KeyHash> libgrp_members;
  std::unordered_map<std::string, LibGrpInfo, KeyHash> libgrp_info;

  const int n_groups = library_matches.size();

  for (int g = 0; g < n_groups; ++g) {
    Rcpp::List grp = library_matches[g];

    std::string compound_name = grp.containsElementNamed("Compound_name")
      ? Rcpp::as<std::string>(grp["Compound_name"]) : "";
    std::string lib_group = grp.containsElementNamed("Lib_group")
      ? Rcpp::as<std::string>(grp["Lib_group"]) : "";
    std::string ion_type = grp.containsElementNamed("Ion_type")
      ? Rcpp::as<std::string>(grp["Ion_type"]) : "";

    double M = grp.containsElementNamed("Compound_M")
      ? Rcpp::as<double>(grp["Compound_M"]) : NA_REAL;
    double precursor_mz = grp.containsElementNamed("Precursor_mz")
      ? Rcpp::as<double>(grp["Precursor_mz"]) : NA_REAL;
    double lib_rt = NA_REAL;
    for (const char* nm : {"Lib_rt", "RetTime", "RetentionTime",
         "RT", "rt", "retention_time"}) {
      if (grp.containsElementNamed(nm)) {
        try { lib_rt = Rcpp::as<double>(grp[nm]); } catch(...) {}
        break;
      }
    }

    Rcpp::CharacterVector fn = grp.containsElementNamed("Matched_features_to_peaks")
      ? (Rcpp::CharacterVector)grp["Matched_features_to_peaks"]
    : Rcpp::CharacterVector();
    Rcpp::NumericVector mz = grp.containsElementNamed("Matched_features_mz")
      ? (Rcpp::NumericVector)grp["Matched_features_mz"]
    : Rcpp::NumericVector();
    Rcpp::NumericVector rt = grp.containsElementNamed("Matched_features_rt")
      ? (Rcpp::NumericVector)grp["Matched_features_rt"]
    : Rcpp::NumericVector(mz.size(), NA_REAL);
    Rcpp::NumericVector inten = grp.containsElementNamed("Matched_features_int")
      ? (Rcpp::NumericVector)grp["Matched_features_int"]
    : Rcpp::NumericVector(mz.size(), NA_REAL);

    if (fn.size() == 0 || mz.size() == 0) continue;
    if (mz.size() != fn.size())
      Rcpp::stop("Group %d: Matched_features_mz length != Matched_features_to_peaks.", g);
    if (rt.size()    != mz.size()) rt    = Rcpp::NumericVector(mz.size(), NA_REAL);
    if (inten.size() != mz.size()) inten = Rcpp::NumericVector(mz.size(), NA_REAL);

    std::string pi_fn = grp.containsElementNamed("feature_name")
      ? Rcpp::as<std::string>(grp["feature_name"]) : "";
    double pi_mz = grp.containsElementNamed("feature_mz")
      ? Rcpp::as<double>(grp["feature_mz"]) : NA_REAL;
    double pi_rt = grp.containsElementNamed("feature_rt")
      ? Rcpp::as<double>(grp["feature_rt"]) : NA_REAL;
    double pi_int = grp.containsElementNamed("feature_int")
      ? Rcpp::as<double>(grp["feature_int"]) : NA_REAL;

    if (!pi_fn.empty() && !Rcpp::NumericVector::is_na(pi_mz)) {
      // check if already present
      bool already_in_fn = false;
      for (int i = 0; i < (int)fn.size(); ++i) {
        if (Rcpp::as<std::string>(fn[i]) == pi_fn) { already_in_fn = true; break; }
      }
      if (!already_in_fn) {
        // prepend PI feature to fn / mz / rt / inten
        int old_n = fn.size();
        Rcpp::CharacterVector fn2(old_n + 1);
        Rcpp::NumericVector   mz2(old_n + 1), rt2(old_n + 1), in2(old_n + 1);
        fn2[0] = pi_fn;  mz2[0] = pi_mz;
        rt2[0] = pi_rt;  in2[0] = Rcpp::NumericVector::is_na(pi_int) ? NA_REAL : pi_int;
        for (int i = 0; i < old_n; ++i) {
          fn2[i+1] = fn[i]; mz2[i+1] = mz[i];
          rt2[i+1] = rt[i]; in2[i+1] = inten[i];
        }
        fn = fn2; mz = mz2; rt = rt2; inten = in2;
      }
    }

    double inner_cos = grp.containsElementNamed("inner_cosine")
      ? Rcpp::as<double>(grp["inner_cosine"]) : NA_REAL;
    double outer_cos = grp.containsElementNamed("outer_cosine")
      ? Rcpp::as<double>(grp["outer_cosine"]) : NA_REAL;
    double match_sc  = grp.containsElementNamed("Match_peak_score")
      ? Rcpp::as<double>(grp["Match_peak_score"]) : NA_REAL;

    // theoretical adduct m/z for this M
    std::vector<double> theo_adduct_mz;
    if (!Rcpp::NumericVector::is_na(M) && !filtered_formulas.empty())
      theo_adduct_mz = parse_adduct_vector(M, filtered_formulas);

    // PI/precursor target
    double PI_target = NA_REAL;
    std::string PI_tag = "";
    {
      std::string it = tolower_copy(ion_type);
      if (!Rcpp::NumericVector::is_na(precursor_mz) &&
          it.find("precursor") != std::string::npos) {
        PI_target = precursor_mz;
        PI_tag    = (polarity == "pos") ? " [M+H]+ " : " [M-H]- ";
      } else if (!Rcpp::NumericVector::is_na(M)) {
        if (it.find("m+h") != std::string::npos) {
          PI_target = M + 1.007276; PI_tag = " [M+H]+ ";
        } else if (it.find("m-h") != std::string::npos) {
          PI_target = M - 1.007276; PI_tag = " [M-H]- ";
        }
      }
    }
    int pi_idx = -1;
    if (!Rcpp::NumericVector::is_na(PI_target)) {

      double pi_tol = mz_tol_mix(PI_target, mz_threshold, pi_ppm);
      double best = 1e99;
      for (int i = 0; i < mz.size(); ++i) {
        if (!Rcpp::NumericVector::is_na(lib_rt) &&
            !Rcpp::NumericVector::is_na(rt[i])) {
            if (std::fabs(rt[i] - lib_rt) > pi_rt_threshold) continue;
        }
        double d = std::fabs(mz[i] - PI_target);
        if (d < best) { best = d; pi_idx = i; }
      }
      if (best > pi_tol) pi_idx = -1;
    }

    // ── Sort group features by mz for NL pass and per-group iso run ──────
    int n_feat = mz.size();
    std::vector<int> ord(n_feat);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b){ return mz[a] < mz[b]; });

    Rcpp::CharacterVector fn_s(n_feat);
    Rcpp::NumericVector   mz_s(n_feat), rt_s(n_feat), in_s(n_feat);
    for (int k = 0; k < n_feat; ++k) {
      fn_s[k] = fn[ord[k]]; mz_s[k] = mz[ord[k]];
      rt_s[k] = rt[ord[k]]; in_s[k] = inten[ord[k]];
    }

    // ── Isotope annotation in a global run ─────────────────────

    std::vector<std::string> iso_s(n_feat, "");
    for (int k = 0; k < n_feat; ++k) {
      std::string f = trim(Rcpp::as<std::string>(fn_s[k]));
      libgrp_members[lib_group].insert(f);
      auto it = iso_label_map.find(f);
      if (it != iso_label_map.end()) iso_s[k] = it->second;
    }
    libgrp_info[lib_group] = {compound_name, M, match_sc, inner_cos, outer_cos};

    // ── Adduct annotation with confidence tier ────────────────────────────
    std::vector<std::string> adduct_s(n_feat,""), adduct_ppm_s(n_feat,""),
    adduct_mda_s(n_feat,""), adduct_conf_s(n_feat,"");
    if (!Rcpp::NumericVector::is_na(M) && !theo_adduct_mz.empty()) {
      size_t L = std::min(theo_adduct_mz.size(), filtered_ions.size());
      for (int i = 0; i < n_feat; ++i) {
        std::unordered_set<std::string, KeyHash> seen;
        std::vector<std::string> h_ann, h_ppm, h_mda, h_conf;
        for (size_t k = 0; k < L; ++k) {
          double theo = theo_adduct_mz[k];
          if (std::isnan(theo)) continue;
          double tol      = mz_tol_mix(theo, mz_threshold, ppm);
          double abs_diff = std::fabs(mz_s[i] - theo);
          if (abs_diff > tol) continue;
          double ppm_err = (theo > 0.0) ? (abs_diff / theo * 1e6) : NA_REAL;
          if (!std::isnan(ppm_err) && ppm_err > 30.0) continue;

          std::ostringstream ann_oss;
          ann_oss << filtered_ions[k] << " " << std::fixed << std::setprecision(6) << M;
          std::string ann = ann_oss.str();
          if (!seen.insert(ann).second) continue;

          std::ostringstream ppm_oss, mda_oss;
          if (!std::isnan(ppm_err))
            ppm_oss << std::fixed << std::setprecision(2) << ppm_err << " ppm";
          else ppm_oss << "NA";
          mda_oss << std::fixed << std::setprecision(4) << (abs_diff * 1e3) << " mDa";

          h_ann.push_back(ann);
          h_ppm.push_back(ppm_oss.str());
          h_mda.push_back(mda_oss.str());
          h_conf.push_back(std::isnan(ppm_err) ? "Level3_Tentative" : ppm_to_tier(ppm_err));
        }
        adduct_s[i]     = join_annotations(h_ann);
        adduct_ppm_s[i] = join_annotations(h_ppm);
        adduct_mda_s[i] = join_annotations(h_mda);
        adduct_conf_s[i]= join_annotations(h_conf);
      }
    }

    // ── NL within group (mz-sorted inputs required) ───────────────────────
    // Runs after adduct annotation check each feature's charge
    // or check its isotope label
    // skip isotope satellites as parents
    std::vector<int> z_s(n_feat, 0);
    for (int k = 0; k < n_feat; ++k) z_s[k] = ion_charge(iso_s[k], adduct_s[k]);
    std::vector<std::string> nl_s = run_nl(
      mz_s, rt_s, fn_s, nl_mass, nl_name, nl_pos, nl_neg,
      polarity, nl_mda, nl_ppm, rt_threshold, iso_s, z_s);

    // unsort — map sorted positions back to original feature order
    std::vector<int> rev_ord(n_feat);
    for (int k = 0; k < n_feat; ++k) rev_ord[ord[k]] = k;

    // ── RT-cluster-based confirmed_M from phrase 1 ─────────────────────────

    if (!Rcpp::NumericVector::is_na(M)) {
      // Separate features into RT-known and RT-unknown
      std::vector<std::pair<double,int>> rt_known;  // {rt, feature_index}
      std::vector<int>                   rt_na_idx;
      for (int i = 0; i < n_feat; ++i) {
        if (!Rcpp::NumericVector::is_na(rt[i]))
          rt_known.push_back({rt[i], i});
        else
          rt_na_idx.push_back(i);
      }

      // Sort RT-known features by RT for single-linkage clustering
      std::sort(rt_known.begin(), rt_known.end());

      // Single-linkage: new cluster when consecutive RT gap > rt_exp_threshold
      std::vector<std::vector<int>> clusters;
      for (auto& p : rt_known) {
        if (clusters.empty() ||
            p.first - rt_known[clusters.back().back()].first > rt_exp_threshold) {
          clusters.push_back({});
        }
        clusters.back().push_back((int)(
            &p - &rt_known[0]));  // index into rt_known
      }

      // Register one confirmed_M per RT cluster
      for (auto& cl : clusters) {
        // Compute median RT of this cluster
        std::vector<double> cl_rts;
        for (int ci : cl) cl_rts.push_back(rt_known[ci].first);
        std::sort(cl_rts.begin(), cl_rts.end());
        int mid = (int)cl_rts.size() / 2;
        double cluster_rt = (cl_rts.size() % 2 == 0)
          ? (cl_rts[mid-1] + cl_rts[mid]) / 2.0
        : cl_rts[mid];

        // Key = M + cluster_rt to allow same M at different RTs
        std::ostringstream mk;
        mk << std::fixed << std::setprecision(6) << M
           << "_rt" << std::setprecision(2) << cluster_rt;
        std::string mkey = mk.str();
        if (cm_found.find(mkey) == cm_found.end()) {
          cm_found[mkey] = (int)cm_M.size();
          cm_M.push_back(M);
          cm_name.push_back(compound_name);
          cm_lib.push_back(lib_group);
          cm_ref_rt.push_back(cluster_rt);
        }
      }

      // Register one confirmed_M for RT-unknown features (ref_rt = NA)
      // only if there are no RT-known clusters at all (otherwise Phase 2
      // will cover them via the RT-gated clusters above).
      if (clusters.empty() && !rt_na_idx.empty()) {
        std::ostringstream mk;
        mk << std::fixed << std::setprecision(6) << M << "_rtNA";
        std::string mkey = mk.str();
        if (cm_found.find(mkey) == cm_found.end()) {
          cm_found[mkey] = (int)cm_M.size();
          cm_M.push_back(M);
          cm_name.push_back(compound_name);
          cm_lib.push_back(lib_group);
          cm_ref_rt.push_back(NA_REAL);
        }
      }
    }

    // ── emit rows ─────────────────────────────────────────────────────────
    for (int i = 0; i < n_feat; ++i) {
      int si = rev_ord[i];
      std::string PI_str = "";
      if (i == pi_idx && !Rcpp::NumericVector::is_na(M)) {
        std::ostringstream ms; ms << std::fixed << std::setprecision(5) << M;
        PI_str = compound_name + PI_tag + ms.str();
      }

      // ── Confidence tier assignment (Phase 1: feature is a library match) ──
      // Priority: Tier1a_AnnoMatch > Tier1b_Isotope > Tier1d_NeutralLoss
      //           > Tier2_Unexplained.
      // Tier1c (MS2 fragment) is not assigned here: it comes from the ISF step
      // (annotateISF) and is merged by join_annotation_results(), which ranks
      // 1a > 1b > 1c > 1d > 2.

      std::string tier;
      bool iso_sat = iso_label_is_satellite(iso_s[si]);

      // A 13C skip for nl

      if (iso_sat) nl_s[si] = "";

      if (!adduct_s[si].empty())  tier = "Tier1a_AnnoMatch";
      else if (iso_sat)           tier = "Tier1b_Isotope";
      else if (!nl_s[si].empty()) tier = "Tier1d_NeutralLoss";
      else                        tier = "Tier2_Unexplained";


      // Track every Phase 1 feature name for Phase 2 to skip
      {
        std::string fn_str = trim(Rcpp::as<std::string>(fn[i]));
        if (phase1_fn_set.insert(fn_str).second)
          phase1_fn_vec.push_back(fn_str);
      }
      rows.push_back(Rcpp::List::create(
          Rcpp::Named("feature_name")          = Rcpp::as<std::string>(fn[i]),
          Rcpp::Named("mz")                    = mz[i],
          Rcpp::Named("rt")                    = rt[i],
          Rcpp::Named("intensity")             = inten[i],
          Rcpp::Named("Compound_name")         = compound_name,
          Rcpp::Named("Lib_group")             = lib_group,
          Rcpp::Named("Compound_M")            = M,
          Rcpp::Named("PI_match")              = PI_str,
          Rcpp::Named("grp_anno_match")      = adduct_s[si],
          Rcpp::Named("grp_anno_ppm")        = adduct_ppm_s[si],
          Rcpp::Named("grp_anno_mda")        = adduct_mda_s[si],
          Rcpp::Named("grp_anno_confidence") = adduct_conf_s[si],
          Rcpp::Named("exp_anno_match")      = std::string(""),
          Rcpp::Named("exp_anno_ppm")        = std::string(""),
          Rcpp::Named("exp_anno_mda")        = std::string(""),
          Rcpp::Named("exp_anno_confidence") = std::string(""),
          Rcpp::Named("NL_match")              = nl_s[si],
          Rcpp::Named("iso_annotation")        = iso_s[si],
          Rcpp::Named("reference_tier")       = tier,
          Rcpp::Named("annotation_phase")      = "Phase1",
          Rcpp::Named("Match_peak_score")      = match_sc,
          Rcpp::Named("inner_cosine")          = inner_cos,
          Rcpp::Named("outer_cosine")          = outer_cos
      ));
    }
  } // end per-group loop

  // ── Phase2_IsoExpansion ──────────────────────────────────────────────────
  // Rule: an isotope satellite gets Tier1b_exp_Isotope for library group L
  // if and only if
  //   (1) it is NOT itself a member of L (members are Phase 1 already), and
  //   (2) the [M] of its global isotope group IS a member of L, and
  //   (3) it lies within rt_exp_threshold of one of L's confirmed_M RTs
  {
    std::unordered_set<std::string, KeyHash> emitted;            // fn||lib_group
    for (auto& lg : libgrp_members) {
      const std::string& L = lg.first;
      const auto& S        = lg.second;
      const LibGrpInfo& info = libgrp_info[L];

      std::vector<double> ref_rts;
      for (size_t ci = 0; ci < cm_lib.size(); ++ci)
        if (cm_lib[ci] == L && !Rcpp::NumericVector::is_na(cm_ref_rt[ci]))
          ref_rts.push_back(cm_ref_rt[ci]);

      // global iso groups whose [M] is a member of L
      std::unordered_set<std::string, KeyHash> gidx_set;
      for (const auto& f : S) {
        auto it = iso_label_map.find(f);
        if (it == iso_label_map.end() || it->second.empty()) continue;
        if (iso_label_is_satellite(it->second)) continue;
        gidx_set.insert(extract_iso_gidx(it->second));
      }

      for (const auto& gidx : gidx_set) {
        auto git = iso_group_map.find(gidx);
        if (git == iso_group_map.end()) continue;
        for (const IsoPoolFeat& pf : git->second) {
          if (S.count(pf.fn)) continue;                          // (1)
          if (!iso_label_is_satellite(pf.label)) continue;
          if (!ref_rts.empty() && !Rcpp::NumericVector::is_na(pf.rt)) {   // (3)
            bool ok = false;
            for (double r : ref_rts)
              if (std::fabs(pf.rt - r) <= rt_exp_threshold) { ok = true; break; }
            if (!ok) continue;
          }
          if (!emitted.insert(pf.fn + "||" + L).second) continue;
          if (phase1_fn_set.insert(pf.fn).second) phase1_fn_vec.push_back(pf.fn);

          rows.push_back(Rcpp::List::create(
            Rcpp::Named("feature_name")        = pf.fn,
            Rcpp::Named("mz")                  = pf.mz,
            Rcpp::Named("rt")                  = pf.rt,
            Rcpp::Named("intensity")           = pf.intensity,
            Rcpp::Named("Compound_name")       = info.compound_name,
            Rcpp::Named("Lib_group")           = L,
            Rcpp::Named("Compound_M")          = info.M,
            Rcpp::Named("PI_match")            = std::string(""),
            Rcpp::Named("grp_anno_match")      = std::string(""),
            Rcpp::Named("grp_anno_ppm")        = std::string(""),
            Rcpp::Named("grp_anno_mda")        = std::string(""),
            Rcpp::Named("grp_anno_confidence") = std::string(""),
            Rcpp::Named("exp_anno_match")      = std::string(""),
            Rcpp::Named("exp_anno_ppm")        = std::string(""),
            Rcpp::Named("exp_anno_mda")        = std::string(""),
            Rcpp::Named("exp_anno_confidence") = std::string(""),
            Rcpp::Named("NL_match")            = std::string(""),
            Rcpp::Named("iso_annotation")      = pf.label,
            Rcpp::Named("reference_tier")      = std::string("Tier1b_exp_Isotope"),
            Rcpp::Named("annotation_phase")    = std::string("Phase2"),
            // not a library match: no library-match scores
            Rcpp::Named("Match_peak_score")    = NA_REAL,
            Rcpp::Named("inner_cosine")        = NA_REAL,
            Rcpp::Named("outer_cosine")        = NA_REAL
          ));
        }
      }
    }
  }

  // ── Phase2_NLExpansion (optional, off by default) ───────────────────────
  // Runs only if nl_expansion = TRUE. Excluded from the reference by default:
  // A feature outside library group L becomes Tier1d_exp_NeutralLoss for L if
  //   (1) it is not a member of L, not an isotope satellite in the global run,
  //       and not an adduct of L's M (not Tier1a_exp in Phase 2);
  //   (2) rt_exp_threshold of one of L's confirmed_M RTs;
  //   (3) a non-ISOTOPE of L ( Phase 1 tier) is the heavier parent feature
  //       within rt_threshold whose m/z difference matches a neutral loss,
  //       tolerance max(nl_mda, parent_mz x nl_ppm); for a z-charged
  //       pair (same z required)
  if (nl_expansion) {
    std::unordered_set<std::string, KeyHash> emitted_nl;          // fn||lib_group
    // adduct annotation of each Phase 1 member (fn||lib_group), for its charge
    std::unordered_map<std::string, std::string, KeyHash> grp_adduct;
    for (const Rcpp::List& r : rows) {
      if (Rcpp::as<std::string>(r["annotation_phase"]) != "Phase1") continue;
      grp_adduct[Rcpp::as<std::string>(r["feature_name"]) + "||" +
        Rcpp::as<std::string>(r["Lib_group"])] =
        Rcpp::as<std::string>(r["grp_anno_match"]);
    }
    for (auto& lg : libgrp_members) {
      const std::string& L = lg.first;
      const auto& S        = lg.second;
      const LibGrpInfo& info = libgrp_info[L];

      std::vector<double> ref_rts;
      for (size_t ci = 0; ci < cm_lib.size(); ++ci)
        if (cm_lib[ci] == L && !Rcpp::NumericVector::is_na(cm_ref_rt[ci]))
          ref_rts.push_back(cm_ref_rt[ci]);

        // parents: non-isotope members of L, with their charge
        struct Parent { std::string fn; double mz, rt; int z; };
        std::vector<Parent> parents;
        for (const auto& f : S) {
          auto it = iso_label_map.find(f);
          if (it != iso_label_map.end() && iso_label_is_satellite(it->second)) continue;
          auto ait = all_feat_map.find(f);
          if (ait == all_feat_map.end() || Rcpp::NumericVector::is_na(ait->second.mz)) continue;
          auto adt = grp_adduct.find(f + "||" + L);
          int zp = ion_charge(it != iso_label_map.end() ? it->second : std::string(""),
                              adt != grp_adduct.end() ? adt->second : std::string(""));
          parents.push_back({f, ait->second.mz, ait->second.rt, zp});
        }
        if (parents.empty()) continue;

        // theoretical adducts of this M
        std::vector<double> theo;
        if (!Rcpp::NumericVector::is_na(info.M) && !filtered_formulas.empty())
          theo = parse_adduct_vector(info.M, filtered_formulas);
        auto is_adduct_of_M = [&](double q) -> bool {
          for (double t : theo) {
            if (std::isnan(t) || t <= 0.0) continue;
            double d = std::fabs(q - t);
            if (d <= mz_tol_mix(t, mz_threshold, ppm_exp) && d / t * 1e6 <= ppm_exp) return true;
          }
          return false;
        };

        for (auto& kv : all_feat_map) {
          const std::string& cfn = kv.first;
          const FeatCoord& c = kv.second;
          if (S.count(cfn)) continue;                                            // (1)
          if (Rcpp::NumericVector::is_na(c.mz)) continue;
          auto ilt = iso_label_map.find(cfn);
          if (ilt != iso_label_map.end() && iso_label_is_satellite(ilt->second)) continue;
          if (!ref_rts.empty() && !Rcpp::NumericVector::is_na(c.rt)) {          // (2)
            bool ok = false;
            for (double r : ref_rts)
              if (std::fabs(c.rt - r) <= rt_exp_threshold) { ok = true; break; }
              if (!ok) continue;
          }
          if (is_adduct_of_M(c.mz)) continue;                                    // (1)

          int cz = charge_from_iso(ilt != iso_label_map.end() ? ilt->second : std::string(""));
          std::vector<std::string> hits;                                         // (3)
          for (const Parent& p : parents) {
            if (p.mz - c.mz <= 0.0) continue;
            if (!Rcpp::NumericVector::is_na(p.rt) && !Rcpp::NumericVector::is_na(c.rt) &&
                std::fabs(p.rt - c.rt) > rt_threshold) continue;
            if (p.z > 0 && cz > 0 && p.z != cz) continue;       // same charge required
            int zc = p.z > 0 ? p.z : (cz > 0 ? cz : 1);
            double diff = (p.mz - c.mz) * zc;                  // loss mass
            double tol  = mz_tol_mix(p.mz, nl_mda, nl_ppm) * zc;           // CHANGED
            for (int k = 0; k < nl_mass.size(); ++k) {
              bool pol_ok = (polarity == "pos")
              ? (Rcpp::as<std::string>(nl_pos[k]) == "+")
                : (Rcpp::as<std::string>(nl_neg[k]) == "+");
              if (!pol_ok) continue;
              if (nl_is_charge_scaled(Rcpp::as<std::string>(nl_name[k]))) continue;
              if (std::fabs(diff - nl_mass[k]) <= tol)
                hits.push_back("<- " + Rcpp::as<std::string>(nl_name[k]) + " (" + p.fn + ")");
            }
          }
          if (hits.empty()) continue;
          if (!emitted_nl.insert(cfn + "||" + L).second) continue;
          if (phase1_fn_set.insert(cfn).second) phase1_fn_vec.push_back(cfn);

          std::string iso_lbl = (ilt != iso_label_map.end()) ? ilt->second : std::string("");
          rows.push_back(Rcpp::List::create(
              Rcpp::Named("feature_name")        = cfn,
              Rcpp::Named("mz")                  = c.mz,
              Rcpp::Named("rt")                  = c.rt,
              Rcpp::Named("intensity")           = c.intensity,
              Rcpp::Named("Compound_name")       = info.compound_name,
              Rcpp::Named("Lib_group")           = L,
              Rcpp::Named("Compound_M")          = info.M,
              Rcpp::Named("PI_match")            = std::string(""),
              Rcpp::Named("grp_anno_match")      = std::string(""),
              Rcpp::Named("grp_anno_ppm")        = std::string(""),
              Rcpp::Named("grp_anno_mda")        = std::string(""),
              Rcpp::Named("grp_anno_confidence") = std::string(""),
              Rcpp::Named("exp_anno_match")      = std::string(""),
              Rcpp::Named("exp_anno_ppm")        = std::string(""),
              Rcpp::Named("exp_anno_mda")        = std::string(""),
              Rcpp::Named("exp_anno_confidence") = std::string(""),
              Rcpp::Named("NL_match")            = join_annotations(hits),
              Rcpp::Named("iso_annotation")      = iso_lbl,
              Rcpp::Named("reference_tier")      = std::string("Tier1d_exp_NeutralLoss"),
              Rcpp::Named("annotation_phase")    = std::string("Phase2"),
              Rcpp::Named("Match_peak_score")    = NA_REAL,
              Rcpp::Named("inner_cosine")        = NA_REAL,
              Rcpp::Named("outer_cosine")        = NA_REAL));
        }
    }
  }

  // ── build iso_labels data.frame for return ────────────────────────────────
  std::vector<std::string> il_fn;
  std::vector<std::string> il_label;
  il_fn.reserve(iso_label_map.size());
  il_label.reserve(iso_label_map.size());
  for (auto& kv : iso_label_map) {
    il_fn.push_back(kv.first);
    il_label.push_back(kv.second);
  }

  // ── assemble return value ─────────────────────────────────────────────────
  Rcpp::List rows_out(rows.size());
  for (int i = 0; i < (int)rows.size(); ++i) rows_out[i] = rows[i];

  Rcpp::DataFrame confirmed_M_df = Rcpp::DataFrame::create(
    Rcpp::Named("M")             = cm_M,
    Rcpp::Named("compound_name") = cm_name,
    Rcpp::Named("lib_group")     = cm_lib,
    Rcpp::Named("ref_rt")        = cm_ref_rt,
    Rcpp::Named("stringsAsFactors") = false
  );

  Rcpp::DataFrame iso_labels_df = Rcpp::DataFrame::create(
    Rcpp::Named("feature_name") = il_fn,
    Rcpp::Named("iso_label")    = il_label,
    Rcpp::Named("stringsAsFactors") = false
  );

  Rcpp::CharacterVector phase1_fn_r(phase1_fn_vec.begin(), phase1_fn_vec.end());

  return Rcpp::List::create(
    Rcpp::Named("rows")             = rows_out,
    Rcpp::Named("confirmed_M")      = confirmed_M_df,
    Rcpp::Named("iso_labels")       = iso_labels_df,
    Rcpp::Named("phase1_features")  = phase1_fn_r
  );
}


// ═══════════════════════════════════════════════════════════════════════════
// EXPORTED FUNCTION 2 — Phase 2: M-expansion on the full feature pool
//
// For each confirmed M (one compound, one RT cluster of its library group)
// this function emits:
//   Tier1a_exp_AnnoMatch   features not assigned in Phase 1 that match an
//                          adduct of M within ppm_exp, and lie within
//                          rt_exp_threshold of ref_rt
//   Tier1b_exp_Isotope     13C isotope satellites of those Tier1a_exp features
//
// Inputs:
//   FT               — full feature pool table
//   confirmed_M_df   — data.frame from Phase 1 ($confirmed_M):
//                      columns M, compound_name, lib_group, ref_rt
//   iso_labels_df    — data.frame from Phase 1 ($iso_labels):
//                      columns feature_name, iso_label
//                      (global isotope labels; not re-run here)
//   phase1_features  — feature names already assigned in Phase 1, including
//                      the Phase 1 isotope / NL expansions; skipped here
//   adducts_df, polarity — same as Phase 1
//   neutral_loss_table, nl_ppm — not used (kept so existing calls still work)
//   mz_threshold     — absolute Da floor (same as Phase 1)
//   ppm_exp          — ppm gate for the adduct search (default 5); keep equal
//                      to ppm_exp of the Phase 1 call
//   rt_exp_threshold — RT window around ref_rt (default 5 s)
//
// Returns a List of Phase 2 annotation rows (same column schema as Phase 1).
// ═══════════════════════════════════════════════════════════════════════════

// [[Rcpp::export]]
Rcpp::List annotate_librarymatch_phase2_cpp(
    Rcpp::DataFrame FT,
    Rcpp::DataFrame confirmed_M_df,
    Rcpp::DataFrame iso_labels_df,
    Rcpp::CharacterVector phase1_features,
    Rcpp::DataFrame adducts_df,
    Rcpp::DataFrame neutral_loss_table,
    std::string     polarity,
    double mz_threshold     = 0.005,
    double ppm_exp          = 5.0,
    double nl_ppm           = 5.0,
    double rt_exp_threshold = 5.0)
{
  // ── normalise polarity ────────────────────────────────────────────────────
  polarity = tolower_copy(polarity);
  if      (polarity == "positive" || polarity == "+" || polarity == "pos") polarity = "pos";
  else if (polarity == "negative" || polarity == "-" || polarity == "neg") polarity = "neg";

  // ── adduct table ──────────────────────────────────────────────────────────
  std::vector<std::string> filtered_ions, filtered_formulas;
  build_adduct_table(adducts_df, polarity, filtered_ions, filtered_formulas);

  (void)neutral_loss_table; (void)nl_ppm;   // not used in Phase 2

  // ── isotope labels from the Phase 1 global run (not re-run here) ──────────
  std::unordered_map<std::string, std::string, KeyHash> iso_label_map;
  {
    Rcpp::CharacterVector il_fn    = iso_labels_df["feature_name"];
    Rcpp::CharacterVector il_label = iso_labels_df["iso_label"];
    for (int i = 0; i < il_fn.size(); ++i)
      iso_label_map[Rcpp::as<std::string>(il_fn[i])] =
        Rcpp::as<std::string>(il_label[i]);
  }

  // ── features already assigned in Phase 1  ──────
  std::unordered_set<std::string, KeyHash> p1_set;
  for (int i = 0; i < phase1_features.size(); ++i)
    p1_set.insert(Rcpp::as<std::string>(phase1_features[i]));

  // ── parse FT ──────────────────────────────────────────────────────────────
  if (FT.nrows() == 0 || !FT.containsElementNamed("feature_name"))
    return Rcpp::List();

  Rcpp::CharacterVector pfn = FT["feature_name"];
  auto get_col = [&](const char* a, const char* b,
                     const char* c) -> Rcpp::NumericVector {
                       if (FT.containsElementNamed(a)) return FT[a];
                       if (FT.containsElementNamed(b)) return FT[b];
                       if (FT.containsElementNamed(c)) return FT[c];
                       return Rcpp::NumericVector(pfn.size(), NA_REAL);
                     };
  Rcpp::NumericVector pmz = get_col("mzmed", "mz",   "m/z");
  Rcpp::NumericVector prt = get_col("rtmed", "rt",   "retention_time");
  Rcpp::NumericVector pin = [&]() -> Rcpp::NumericVector {
    for (const char* nm : {"intensity_median","intensity_mean","median_intensity",
         "intensity","maxo","into","intb","maxInt","intf"}) {
      if (FT.containsElementNamed(nm)) return FT[nm];
    }
    return Rcpp::NumericVector(pfn.size(), NA_REAL);
  }();
  int np = pfn.size();

  // ── parse confirmed_M_df ──────────────────────────────────────────────────
  Rcpp::NumericVector   cm_M       = confirmed_M_df["M"];
  Rcpp::CharacterVector cm_name    = confirmed_M_df["compound_name"];
  Rcpp::CharacterVector cm_lib     = confirmed_M_df["lib_group"];
  Rcpp::NumericVector   cm_ref_rt  = confirmed_M_df["ref_rt"];
  int n_M = cm_M.size();

  // ── Phase 2 expansion, one confirmed M at a time ──────────────────────────
  std::vector<Rcpp::List> rows;

  for (int m = 0; m < n_M; ++m) {
    double M       = cm_M[m];
    double ref_rt  = cm_ref_rt[m];
    std::string compound_name = Rcpp::as<std::string>(cm_name[m]);
    std::string lib_group     = Rcpp::as<std::string>(cm_lib[m]);

    if (Rcpp::NumericVector::is_na(M)) continue;

    std::vector<double> theo_mz = parse_adduct_vector(M, filtered_formulas);
    size_t L = std::min(theo_mz.size(), filtered_ions.size());

    // ── adduct search ──────────────────────────
    struct ExpFeatAgg {
      std::string fn;
      double mz, rt, intensity;
      std::vector<std::string> adduct_ions;
      std::vector<double>      ppm_errs, mda_errs;
    };
    std::unordered_map<std::string, ExpFeatAgg, KeyHash> exp_map;

    for (int p = 0; p < np; ++p) {
      std::string fn_p = trim(Rcpp::as<std::string>(pfn[p]));
      if (p1_set.count(fn_p)) continue;
      if (Rcpp::NumericVector::is_na(pmz[p])) continue;

      double feat_mz = pmz[p];
      double feat_rt = prt[p];

      if (!Rcpp::NumericVector::is_na(ref_rt) &&
          !Rcpp::NumericVector::is_na(feat_rt)) {
          if (std::fabs(feat_rt - ref_rt) > rt_exp_threshold) continue;
      }

      for (size_t k = 0; k < L; ++k) {
        double theo = theo_mz[k];
        if (std::isnan(theo)) continue;
        double tol      = mz_tol_mix(theo, mz_threshold, ppm_exp);
        double abs_diff = std::fabs(feat_mz - theo);
        if (abs_diff > tol) continue;
        double ppm_err = (theo > 0.0) ? (abs_diff / theo * 1e6) : NA_REAL;
        if (!std::isnan(ppm_err) && ppm_err > ppm_exp) continue;

        // a feature enters exp_map only here, i.e. only with an adduct match
        auto& agg = exp_map[fn_p];
        agg.fn        = fn_p;
        agg.mz        = feat_mz;
        agg.rt        = feat_rt;
        agg.intensity = Rcpp::NumericVector::is_na(pin[p]) ? NA_REAL : (double)pin[p];
        agg.adduct_ions.push_back(filtered_ions[k]);
        agg.ppm_errs.push_back(ppm_err);
        agg.mda_errs.push_back(abs_diff * 1e3);
      }
    }

    if (exp_map.empty()) continue;

    // ── flatten to one record per feature (adduct / ppm / mDa strings) ──────
    struct ExpFlat {
      std::string fn, adduct_str, ppm_str, mda_str, conf;
      double mz, rt, intensity, best_ppm;
    };
    std::vector<ExpFlat> exp_feats;
    exp_feats.reserve(exp_map.size());

    for (auto& kv : exp_map) {
      const ExpFeatAgg& agg = kv.second;
      std::vector<std::string> ann_p, ppm_p, mda_p;
      double best_ppm = std::numeric_limits<double>::quiet_NaN();
      double best_mda = std::numeric_limits<double>::quiet_NaN();
      for (size_t i = 0; i < agg.adduct_ions.size(); ++i) {
        std::ostringstream a, p, md;
        a << agg.adduct_ions[i] << " " << std::fixed << std::setprecision(6) << M;
        if (!std::isnan(agg.ppm_errs[i]))
          p << std::fixed << std::setprecision(2) << agg.ppm_errs[i] << " ppm";
        else p << "NA";
        md << std::fixed << std::setprecision(4) << agg.mda_errs[i] << " mDa";
        ann_p.push_back(a.str());
        ppm_p.push_back(p.str());
        mda_p.push_back(md.str());
        if (std::isnan(best_ppm) ||
            (!std::isnan(agg.ppm_errs[i]) && agg.ppm_errs[i] < best_ppm))
          best_ppm = agg.ppm_errs[i];
        if (std::isnan(best_mda) || agg.mda_errs[i] < best_mda)
          best_mda = agg.mda_errs[i];
      }
      std::string conf = std::isnan(best_ppm) ? "Level3_Tentative"
      : ppm_to_tier(best_ppm);
      exp_feats.push_back({
        agg.fn,
        join_annotations(ann_p),
        join_annotations(ppm_p),
        join_annotations(mda_p),
        conf,
        agg.mz, agg.rt, agg.intensity, best_ppm
      });
    }

    // sort by m/z (stable output order)
    std::sort(exp_feats.begin(), exp_feats.end(),
              [](const ExpFlat& a, const ExpFlat& b){ return a.mz < b.mz; });
    int n_exp = (int)exp_feats.size();

    // ── emit Tier1a_exp rows ─────────────────────────────────────────────────
    for (int i = 0; i < n_exp; ++i) {
      const ExpFlat& ef = exp_feats[i];

      // isotope label from the global run
      std::string iso_str = "";
      {
        auto it2 = iso_label_map.find(ef.fn);
        if (it2 != iso_label_map.end()) iso_str = it2->second;
      }

      // every feature here was selected by the adduct search
      const std::string tier = "Tier1a_exp_AnnoMatch";

      rows.push_back(Rcpp::List::create(
          Rcpp::Named("feature_name")        = ef.fn,
          Rcpp::Named("mz")                  = ef.mz,
          Rcpp::Named("rt")                  = ef.rt,
          Rcpp::Named("intensity")           = ef.intensity,
          Rcpp::Named("Compound_name")       = compound_name,
          Rcpp::Named("Lib_group")           = lib_group,
          Rcpp::Named("Compound_M")          = M,
          Rcpp::Named("PI_match")            = std::string(""),
          Rcpp::Named("grp_anno_match")      = std::string(""),
          Rcpp::Named("grp_anno_ppm")        = std::string(""),
          Rcpp::Named("grp_anno_mda")        = std::string(""),
          Rcpp::Named("grp_anno_confidence") = std::string(""),
          Rcpp::Named("exp_anno_match")      = ef.adduct_str,
          Rcpp::Named("exp_anno_ppm")        = ef.ppm_str,
          Rcpp::Named("exp_anno_mda")        = ef.mda_str,
          Rcpp::Named("exp_anno_confidence") = ef.conf,
          Rcpp::Named("NL_match")            = std::string(""),
          Rcpp::Named("iso_annotation")      = iso_str,
          Rcpp::Named("reference_tier")      = tier,
          Rcpp::Named("annotation_phase")    = "Phase2",
          Rcpp::Named("Match_peak_score")    = NA_REAL,
          Rcpp::Named("inner_cosine")        = NA_REAL,
          Rcpp::Named("outer_cosine")        = NA_REAL
      ));
    }

    // ── Isotope satellite expansion for this compound ─────────────


    {
      // isotope groups whose [M] is a Tier1a_exp feature of this M
      std::unordered_set<std::string, KeyHash> touched_gidx;
      for (int i = 0; i < n_exp; ++i) {
        auto it2 = iso_label_map.find(exp_feats[i].fn);
        if (it2 == iso_label_map.end() || it2->second.empty()) continue;
        const std::string& glbl = it2->second;
        if (iso_label_is_satellite(glbl)) continue;
        size_t b1 = glbl.find('['), e1 = glbl.find(']');
        if (b1 == std::string::npos || e1 == std::string::npos) continue;
        touched_gidx.insert(glbl.substr(b1 + 1, e1 - b1 - 1));
      }

      if (!touched_gidx.empty()) {
        std::unordered_map<std::string, std::vector<std::pair<std::string,std::string>>,
                           KeyHash> grp_members;
        for (auto& kv2 : iso_label_map) {
          if (kv2.second.empty()) continue;
          size_t b1 = kv2.second.find('['), e1 = kv2.second.find(']');
          if (b1 == std::string::npos || e1 == std::string::npos) continue;
          std::string gidx2 = kv2.second.substr(b1 + 1, e1 - b1 - 1);
          if (!touched_gidx.count(gidx2)) continue;
          grp_members[gidx2].push_back({kv2.first, kv2.second});
        }

        std::unordered_set<std::string, KeyHash> already_emitted_this_M;
        for (int i = 0; i < n_exp; ++i)
          already_emitted_this_M.insert(exp_feats[i].fn);

        std::unordered_map<std::string, int, KeyHash> pool_idx_map;
        for (int p2 = 0; p2 < np; ++p2)
          pool_idx_map[trim(Rcpp::as<std::string>(pfn[p2]))] = p2;

        for (auto& gkv : grp_members) {
          for (auto& member : gkv.second) {
            const std::string& sat_fn  = member.first;
            const std::string& sat_lbl = member.second;

            if (already_emitted_this_M.count(sat_fn)) continue;   // already a row
            if (!iso_label_is_satellite(sat_lbl)) continue;      // satellites only
            if (p1_set.count(sat_fn)) continue;                  // assigned in Phase 1

            auto pidx_it = pool_idx_map.find(sat_fn);
            if (pidx_it == pool_idx_map.end()) continue;         // not in FT
            int pidx = pidx_it->second;

            // RT gate: within rt_exp_threshold of ref_rt
            if (!Rcpp::NumericVector::is_na(ref_rt) &&
                !Rcpp::NumericVector::is_na(prt[pidx])) {
                if (std::fabs(prt[pidx] - ref_rt) > rt_exp_threshold) continue;
            }

            already_emitted_this_M.insert(sat_fn);

            rows.push_back(Rcpp::List::create(
                Rcpp::Named("feature_name")        = sat_fn,
                Rcpp::Named("mz")                  = (double)pmz[pidx],
                Rcpp::Named("rt")                  = (double)prt[pidx],
                Rcpp::Named("intensity")           = Rcpp::NumericVector::is_na(pin[pidx])
                             ? NA_REAL : (double)pin[pidx],
                                                    Rcpp::Named("Compound_name")       = compound_name,
                                                    Rcpp::Named("Lib_group")           = lib_group,
                                                    Rcpp::Named("Compound_M")          = M,
                                                    Rcpp::Named("PI_match")            = std::string(""),
                                                    Rcpp::Named("grp_anno_match")      = std::string(""),
                                                    Rcpp::Named("grp_anno_ppm")        = std::string(""),
                                                    Rcpp::Named("grp_anno_mda")        = std::string(""),
                                                    Rcpp::Named("grp_anno_confidence") = std::string(""),
                                                    Rcpp::Named("exp_anno_match")      = std::string(""),
                                                    Rcpp::Named("exp_anno_ppm")        = std::string(""),
                                                    Rcpp::Named("exp_anno_mda")        = std::string(""),
                                                    Rcpp::Named("exp_anno_confidence") = std::string(""),
                                                    Rcpp::Named("NL_match")            = std::string(""),
                                                    Rcpp::Named("iso_annotation")      = sat_lbl,
                                                    Rcpp::Named("reference_tier")      = std::string("Tier1b_exp_Isotope"),
                                                    Rcpp::Named("annotation_phase")    = std::string("Phase2"),
                                                    Rcpp::Named("Match_peak_score")    = NA_REAL,
                                                    Rcpp::Named("inner_cosine")        = NA_REAL,
                                                    Rcpp::Named("outer_cosine")        = NA_REAL
            ));
          }
        }
      }
    }
  } //  M

  Rcpp::List out(rows.size());
  for (int i = 0; i < (int)rows.size(); ++i) out[i] = rows[i];
  return out;
}

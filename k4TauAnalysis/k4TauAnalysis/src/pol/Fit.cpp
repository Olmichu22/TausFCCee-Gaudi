#include "k4TauAnalysis/pol/Fit.h"

#include "TFile.h"
#include "TH1D.h"
#include "TMinuit.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <random>
#include <stdexcept>

namespace tautool::pol {

BgMode bgModeFromString(const std::string& s) {
  if (s == "none" || s == "nobg") {
    return BgMode::None;
  }
  if (s == "total") {
    return BgMode::Total;
  }
  if (s == "mig") {
    return BgMode::Mig;
  }
  if (s == "ext") {
    return BgMode::Ext;
  }
  if (s == "split") {
    return BgMode::Split;
  }
  throw std::invalid_argument("unknown bg mode " + s);
}

std::string bgModeTag(BgMode m) {
  switch (m) {
  case BgMode::None:
    return "_def_nobg";
  case BgMode::Mig:
    return "_def_migonly";
  case BgMode::Ext:
    return "_def_extonly";
  case BgMode::Split:
    return "_def_split";
  default:
    return "_def";
  }
}

namespace {
const char* kExtNames[] = {"Zqq", "Bhabha", "Zee"};  // fitPolAssym.EXT_BG_NAMES (sum order)

std::unique_ptr<TH1D> get(TFile& f, const std::string& name) {
  auto* h = f.Get<TH1>(name.c_str());
  if (!h) {
    return nullptr;
  }
  std::unique_ptr<TH1D> out(static_cast<TH1D*>(h->Clone()));
  out->SetDirectory(nullptr);
  return out;
}

std::vector<double> contents(const TH1D* h) {
  std::vector<double> v;
  if (!h) {
    return v;
  }
  for (int i = 0; i <= h->GetNbinsX() + 1; ++i) {
    v.push_back(h->GetBinContent(i));
  }
  return v;
}

// Pseudo-data components of fitPolAssym for a given background mode
std::vector<std::string> dataComponents(BgMode m) {
  switch (m) {
  case BgMode::None:
    return {"_SIGNAL"};
  case BgMode::Total:
    return {"_SIGNAL", "_BG"};
  case BgMode::Mig:
    return {"_SIGNAL", "_BG_migrations"};
  case BgMode::Ext:
    return {"_SIGNAL", "_BG_Zqq", "_BG_Bhabha", "_BG_Zee"};
  case BgMode::Split:
    return {"_SIGNAL", "_BG_migrations", "_BG_Zqq", "_BG_Bhabha", "_BG_Zee"};
  }
  return {};
}

BinTemplates readBin(TFile& f, TFile* dataFile, const std::string& sfx, const FitOptions& opt, int rebin) {
  BinTemplates t;
  auto sm = get(f, "histo_SIGNAL" + sfx);
  auto p1 = get(f, "histo_SIGNAL_P1" + sfx);
  auto m1 = get(f, "histo_SIGNAL_M1" + sfx);
  auto bg = get(f, "histo_BG" + sfx);
  auto mig = get(f, "histo_BG_migrations" + sfx);
  if (!sm || !p1 || !m1) {
    throw std::runtime_error("missing signal templates for bin" + sfx);
  }
  std::unique_ptr<TH1D> ext;
  for (const char* n : kExtNames) {
    if (auto h = get(f, std::string("histo_BG_") + n + sfx)) {
      if (!ext) {
        ext = std::move(h);
      } else {
        ext->Add(h.get());
      }
    }
  }
  // Pseudo-data, built before the rebin as the original
  std::unique_ptr<TH1D> data;
  if (dataFile) {
    for (const auto& c : dataComponents(opt.bgMode)) {
      auto h = get(*dataFile, "histo" + c + sfx);
      if (!h) {
        if (c == "_SIGNAL" || c == "_BG" || c == "_BG_migrations") {
          throw std::runtime_error("missing histo" + c + sfx + " in the data input");
        }
        continue;
      }
      if (!data) {
        data = std::move(h);
      } else {
        data->Add(h.get());
      }
    }
  } else {
    data.reset(static_cast<TH1D*>(sm->Clone()));
    data->SetDirectory(nullptr);
    switch (opt.bgMode) {
    case BgMode::Total:
      data->Add(bg.get());
      break;
    case BgMode::Mig:
      data->Add(mig.get());
      break;
    case BgMode::Ext:
      data->Add(ext.get());
      break;
    case BgMode::Split:
      data->Add(mig.get());
      data->Add(ext.get());
      break;
    case BgMode::None:
      break;
    }
  }
  for (TH1D* h : {data.get(), m1.get(), p1.get(), bg.get(), mig.get(), ext.get(), sm.get()}) {
    if (h && rebin > 1) {
      h->Rebin(rebin);
    }
  }
  t.signal = contents(sm.get());
  t.ptauP1 = contents(p1.get());
  t.ptauM1 = contents(m1.get());
  t.bgTotal = contents(bg.get());
  t.bgMig = contents(mig.get());
  t.bgExt = contents(ext.get());
  t.data = contents(data.get());
  return t;
}

// ── TMinuit FCNs (fitPolAssym my_minimization / my_minimization2) ──
const BinTemplates* gBin = nullptr;
BgMode gMode = BgMode::Total;
bool gLikelihood = true;

void binFcn(int& /*npar*/, double* /*gin*/, double& f, double* par, int /*iflag*/) {
  const BinTemplates& t = *gBin;
  const int last = static_cast<int>(t.data.size()) - 1;  // overflow bin, included
  double val = 0.0;
  for (int i = 1; i <= last; ++i) {
    const double observed = t.data[i];
    double bg = 0.0;
    switch (gMode) {
    case BgMode::Total:
      bg = par[2] * t.bgTotal[i];
      break;
    case BgMode::Mig:
      bg = par[2] * t.bgMig[i];
      break;
    case BgMode::Ext:
      bg = par[2] * t.bgExt[i];
      break;
    case BgMode::Split:
      bg = par[2] * t.bgMig[i] + par[3] * t.bgExt[i];
      break;
    case BgMode::None:
      break;
    }
    const double nm1 = (1 - par[1]) / 2 * t.ptauM1[i];
    const double np1 = (1 + par[1]) / 2 * t.ptauP1[i];
    const double expected = bg + par[0] * (nm1 + np1);
    if (expected <= 0) {
      continue;
    }
    if (gLikelihood) {
      val += 2 * (expected - observed);
      if (observed > 0) {
        val += 2 * observed * std::log(observed / expected);
      }
    } else {
      val += (observed - expected) * (observed - expected) / expected;
    }
  }
  f = val;
}

const std::vector<double>*gCentres = nullptr, *gPol = nullptr, *gPolErr = nullptr;

void asymFcn(int& /*npar*/, double* /*gin*/, double& f, double* par, int /*iflag*/) {
  double val = 0.0;
  for (std::size_t b = 0; b < gCentres->size(); ++b) {
    const double c = (*gCentres)[b], obs = (*gPol)[b], err = (*gPolErr)[b];
    if (err == 0) {
      continue;
    }
    const double aTau = par[0], aE = par[1];
    const double expv = -(aTau * (1 + c * c) + 2 * aE * c) / (1 + c * c + 2 * aE * aTau * c);
    val += (obs - expv) * (obs - expv) / (err * err);
  }
  f = val;
}
} // namespace

BinnedInput readBined(const std::string& path, const FitOptions& opt, int nBins, int rebin) {
  BinnedInput in;
  std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
  if (!f || f->IsZombie()) {
    throw std::runtime_error("cannot open " + path);
  }
  std::unique_ptr<TFile> df;
  if (opt.dataInput) {
    df.reset(TFile::Open(opt.dataInput->c_str()));
    if (!df || df->IsZombie()) {
      throw std::runtime_error("cannot open " + *opt.dataInput);
    }
  }
  const double binSize = 100.0 / nBins;
  for (int b = 0; b < nBins; ++b) {
    BinTemplates t = readBin(*f, df.get(), "_" + std::to_string(b), opt, rebin);
    t.cosMin = b * binSize / 100 * 2 - 1;
    t.cosMax = (b + 1) * binSize / 100 * 2 - 1;
    in.bins.push_back(std::move(t));
  }
  in.full = readBin(*f, df.get(), "_full", opt, rebin);
  auto integral = [&](const std::string& n) {
    auto h = get(*f, n);
    return h ? h->Integral() : 0.0;
  };
  in.nSignal = integral("histo_SIGNAL_full");
  in.nMig = integral("histo_BG_migrations_full");
  for (const char* n : kExtNames) {
    in.nExternal.emplace_back(n, integral(std::string("histo_BG_") + n + "_full"));
  }
  if (opt.toySeed) {
    // Every bin (under/overflow included) replaced by a Poisson draw around the Asimov value
    std::mt19937_64 rng(*opt.toySeed);
    auto fluctuate = [&](BinTemplates& t) {
      for (double& v : t.data) {
        std::poisson_distribution<long> pd(std::max(v, 0.0));
        v = v > 0 ? static_cast<double>(pd(rng)) : 0.0;
      }
    };
    for (auto& t : in.bins) {
      fluctuate(t);
    }
    fluctuate(in.full);
  }
  return in;
}

BinFitResult fitBin(const BinTemplates& t, const FitOptions& opt) {
  gBin = &t;
  gMode = opt.bgMode;
  gLikelihood = opt.likelihood;
  const int npar = opt.bgMode == BgMode::None ? 2 : opt.bgMode == BgMode::Split ? 4 : 3;
  constexpr double kBgScaleMax = 1000;
  TMinuit minuit(npar);
  minuit.SetFCN(binFcn);
  minuit.SetPrintLevel(opt.quiet ? -1 : 1);
  minuit.DefineParameter(0, "scale_signal", 1.0, 0.01, 0, 10);
  minuit.DefineParameter(1, "pol", 0.15, 0.0001, -1, 1);
  if (opt.bgMode == BgMode::Split) {
    minuit.DefineParameter(2, "scale_bg_mig", 1.0, 0.01, 0, kBgScaleMax);
    minuit.DefineParameter(3, "scale_bg_ext", 1.0, 0.01, 0, kBgScaleMax);
  } else if (opt.bgMode != BgMode::None) {
    minuit.DefineParameter(2, "scale_bg", 1.0, 0.01, 0, kBgScaleMax);
  }
  BinFitResult r;
  r.status = minuit.Command("MIGRAD");
  minuit.GetParameter(0, r.scaleSignal, r.scaleSignalErr);
  minuit.GetParameter(1, r.pol, r.polErr);
  if (opt.bgMode == BgMode::Split) {
    minuit.GetParameter(2, r.scaleBgMig, r.scaleBgMigErr);
    minuit.GetParameter(3, r.scaleBgExt, r.scaleBgExtErr);
  } else if (opt.bgMode != BgMode::None) {
    minuit.GetParameter(2, r.scaleBg, r.scaleBgErr);
  }
  gBin = nullptr;
  return r;
}

AsymmetryResult fitAsymmetry(const std::vector<double>& centres, const std::vector<double>& pol,
                             const std::vector<double>& polErr, bool quiet) {
  gCentres = &centres;
  gPol = &pol;
  gPolErr = &polErr;
  TMinuit minuit(2);
  minuit.SetFCN(asymFcn);
  if (quiet) {
    minuit.SetPrintLevel(-1);
  }
  minuit.DefineParameter(0, "Atau", 0.14, 1e-5, 0, 0.2);
  minuit.DefineParameter(1, "Ae", 0.16, 1e-5, 0, 0.2);
  minuit.Command("MIGRAD");
  AsymmetryResult r;
  minuit.GetParameter(0, r.aTau, r.aTauErr);
  minuit.GetParameter(1, r.aE, r.aEErr);
  const double ae = r.aE;
  r.gvga = (1 - std::sqrt(1 - ae * ae)) / ae;
  const double term1 = (ae * ae) / std::sqrt(1 - ae * ae);
  const double term2 = 1 - std::sqrt(1 - ae * ae);
  const double dgv = (term1 - term2) / (ae * ae);
  r.gvgaErr = std::abs(dgv) * r.aEErr;
  r.sin2eff = (1 - r.gvga) / 4;
  r.sin2effErr = r.gvgaErr / 4;
  gCentres = gPol = gPolErr = nullptr;
  return r;
}

FitResult runFit(const BinnedInput& in, const FitOptions& opt) {
  FitResult r;
  std::vector<double> centres, pol, err;
  for (const auto& t : in.bins) {
    r.bins.push_back(fitBin(t, opt));
    centres.push_back(0.5 * (t.cosMin + t.cosMax));
    pol.push_back(r.bins.back().pol);
    err.push_back(r.bins.back().polErr);
  }
  r.full = fitBin(in.full, opt);
  r.asym = fitAsymmetry(centres, pol, err, opt.quiet);
  return r;
}

void writeFitResults(const std::string& outdir, const BinnedInput& in, const FitResult& r, const FitOptions& opt) {
  std::filesystem::create_directories(outdir);
  const std::string tag = bgModeTag(opt.bgMode);
  if (FILE* f = std::fopen((outdir + "/asymmetry_results" + tag + ".txt").c_str(), "w")) {
    std::fprintf(f, "# Asymmetry fit results\n");
    std::fprintf(f, "Atau        %.6f  %.6f\n", r.asym.aTau, r.asym.aTauErr);
    std::fprintf(f, "Ae          %.6f  %.6f\n", r.asym.aE, r.asym.aEErr);
    std::fprintf(f, "gv/ga       %.6f  %.6f\n", r.asym.gvga, r.asym.gvgaErr);
    std::fprintf(f, "sin2theta_eff  %.6f  %.6f\n", r.asym.sin2eff, r.asym.sin2effErr);
    std::fclose(f);
  }
  // Same numbers at full precision, for the validation
  if (FILE* f = std::fopen((outdir + "/fit_full_precision" + tag + ".txt").c_str(), "w")) {
    std::fprintf(f, "Atau %.17g %.17g\nAe %.17g %.17g\nsin2theta_eff %.17g %.17g\n", r.asym.aTau, r.asym.aTauErr, r.asym.aE,
                 r.asym.aEErr, r.asym.sin2eff, r.asym.sin2effErr);
    for (std::size_t b = 0; b <= r.bins.size(); ++b) {
      const BinFitResult& x = b < r.bins.size() ? r.bins[b] : r.full;
      std::fprintf(f, "bin %zu %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", b, x.scaleSignal, x.scaleSignalErr,
                   x.pol, x.polErr, x.scaleBg, x.scaleBgErr, x.scaleBgMig, x.scaleBgMigErr, x.scaleBgExt, x.scaleBgExtErr);
    }
    std::fclose(f);
  }
  if (FILE* f = std::fopen((outdir + "/fit_parameters_per_bin" + tag + ".txt").c_str(), "w")) {
    std::fprintf(f, "# bin  cos_min  cos_max  scale_sig  err  pol  err  scale_bg  err  scale_bg_mig  err  scale_bg_ext  err\n");
    auto row = [&](int b, const BinTemplates& t, const BinFitResult& x) {
      std::fprintf(f, "%2d  % .4f  % .4f  % .5f  % .5f  % .6f  % .6f  % .5f  % .5f  % .5f  % .5f  % .5f  % .5f\n", b, t.cosMin,
                   t.cosMax, x.scaleSignal, x.scaleSignalErr, x.pol, x.polErr, x.scaleBg, x.scaleBgErr, x.scaleBgMig,
                   x.scaleBgMigErr, x.scaleBgExt, x.scaleBgExtErr);
    };
    for (std::size_t b = 0; b < in.bins.size(); ++b) {
      row(static_cast<int>(b), in.bins[b], r.bins[b]);
    }
    row(static_cast<int>(in.bins.size()), in.full, r.full);
    std::fclose(f);
  }
  if (FILE* f = std::fopen((outdir + "/event_counts" + tag + ".txt").c_str(), "w")) {
    double nExt = 0;
    for (const auto& [n, v] : in.nExternal) {
      nExt += v;
    }
    const double tot = in.nSignal + in.nMig + nExt;
    auto pct = [&](double v) { return tot ? 100 * v / tot : 0.0; };
    std::fprintf(f, "%-22s %12s %8s\n", "Source", "Events", "%");
    std::fprintf(f, "--------------------------------------------\n");
    std::fprintf(f, "%-22s %12.1f %7.2f%%\n", "Signal (SS)", in.nSignal, pct(in.nSignal));
    std::fprintf(f, "%-22s %12.1f %7.2f%%\n", "BG migrations", in.nMig, pct(in.nMig));
    for (const auto& [n, v] : in.nExternal) {
      if (v > 0) {
        std::fprintf(f, "%-22s %12.1f %7.2f%%\n", ("BG " + n).c_str(), v, pct(v));
      }
    }
    if (nExt > 0) {
      std::fprintf(f, "%-22s %12.1f %7.2f%%\n", "BG external (total)", nExt, pct(nExt));
    }
    std::fprintf(f, "--------------------------------------------\n");
    std::fprintf(f, "%-22s %12.1f %8s\n", "Total", tot, "100.00%");
    std::fclose(f);
  }
}

} // namespace tautool::pol

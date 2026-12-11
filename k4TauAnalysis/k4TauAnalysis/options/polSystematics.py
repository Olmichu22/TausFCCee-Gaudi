"""Object-level systematic variations of the polarisation analysis, read from a systematics
YAML in the format of the original (config/systematics/err_sys.yml):

    photon_config:
      energy:    {factor: F, const: C}            or a list of them (optional 'name')
      direction: {sigma_theta: S}                 or a list
      charged:   {const: C}                       or a list

Same validation and the same variation names as TauAnalysis/TTreesTausLong.photon_variations:
PhEnUp/PhEnDown[_<tag>], PhDir[_<tag>][_seed<seed>], ChPUp/ChPDown[_<tag>], with tags c0p01,
f0p1_c0p01, s0p001 (or the 'name' of the point). A single mapping keeps the untagged suffix.

    variations(yaml_path, seeds) -> [Variation(suffix, kind, factor, const, sigma_theta, seed)]
    pfo_variation(v, ...)        -> the PFOVariation configurable of one variation
"""
import math
import re
from collections import namedtuple

import yaml

Variation = namedtuple("Variation", "suffix kind factor const sigma_theta seed")

_KEYS = {"energy": ("factor", "const"), "direction": ("sigma_theta",), "charged": ("const",)}
_NAME_RE = re.compile(r"^[A-Za-z0-9_]+$")


def _value_tag(value):
    return f"{value:g}".replace(".", "p").replace("-", "m").replace("+", "")


def _default_tag(section, clean):
    if section == "energy":
        ctag = "c" + _value_tag(clean["const"])
        return ctag if clean["factor"] == 0 else "f" + _value_tag(clean["factor"]) + "_" + ctag
    if section == "charged":
        return "c" + _value_tag(clean["const"])
    return "s" + _value_tag(clean["sigma_theta"])


def variations_from_config(photon_config, seeds=(12345,)):
    seeds = list(seeds)
    if (not seeds or len(set(seeds)) != len(seeds)
            or any(isinstance(s, bool) or not isinstance(s, int) or s < 0 for s in seeds)):
        raise ValueError(f"seeds must be distinct non-negative integers, got {seeds}")
    if not photon_config:
        return []
    if not isinstance(photon_config, dict):
        raise ValueError("photon_config must be a mapping")
    unknown = set(photon_config) - set(_KEYS)
    if unknown:
        raise ValueError(f"unknown photon_config section(s) {sorted(unknown)}; allowed {sorted(_KEYS)}")
    out = []
    for section in ("energy", "direction", "charged"):
        cfg_section = photon_config.get(section)
        if not cfg_section:
            continue
        tagged = isinstance(cfg_section, list)
        points = cfg_section if tagged else [cfg_section]
        required = _KEYS[section]
        for n, cfg in enumerate(points):
            where = f"photon_config.{section}[{n}]" if tagged else f"photon_config.{section}"
            if not isinstance(cfg, dict):
                raise ValueError(f"{where} must be a mapping")
            allowed = set(required) | ({"name"} if tagged else set())
            bad, missing = set(cfg) - allowed, [k for k in required if k not in cfg]
            if bad or missing:
                raise ValueError(f"{where}: unknown keys {sorted(bad)}, missing {missing}; expected {list(required)}")
            clean = {}
            for k in required:
                clean[k] = float(cfg[k])
                if not math.isfinite(clean[k]) or clean[k] < 0:
                    raise ValueError(f"{where}.{k} must be finite and >= 0, got {clean[k]}")
            tag = ""
            if tagged:
                name = cfg.get("name", _default_tag(section, clean))
                if not isinstance(name, str) or not _NAME_RE.match(name):
                    raise ValueError(f"{where}.name must be letters, digits and '_', got {name!r}")
                tag = "_" + name
            if section == "energy":
                for kind in ("PhEnUp", "PhEnDown"):
                    out.append(Variation(kind + tag, kind, clean["factor"], clean["const"], 0.0, None))
            elif section == "charged":
                for kind in ("ChPUp", "ChPDown"):
                    out.append(Variation(kind + tag, kind, 0.0, clean["const"], 0.0, None))
            else:
                for seed in seeds:
                    stag = f"_seed{seed}" if len(seeds) > 1 else ""
                    out.append(Variation("PhDir" + tag + stag, "PhDir", 0.0, 0.0, clean["sigma_theta"], seed))
    suffixes = [v.suffix for v in out]
    repeated = sorted({s for s in suffixes if suffixes.count(s) > 1})
    if repeated:
        raise ValueError(f"repeated variation suffix(es) {repeated}; give each point a different 'name'")
    return out


def variations(yaml_path, seeds=(12345,)):
    with open(yaml_path) as f:
        cfg = yaml.safe_load(f) or {}
    return variations_from_config(cfg.get("photon_config", {}), seeds)


def pfo_variation(v, input_pfos="PandoraPFOs", header="EventHeader", **kwargs):
    """PFOVariation configurable of variation v; output collection <input_pfos>_<suffix>."""
    from Configurables import PFOVariation
    return PFOVariation(f"PFOVariation_{v.suffix}",
                        EventHeader=[header], InputPFOs=[input_pfos],
                        OutputPFOs=[f"{input_pfos}_{v.suffix}"],
                        Kind=v.kind, Factor=v.factor, Constant=v.const,
                        SigmaTheta=v.sigma_theta, Seed=v.seed if v.seed is not None else 12345,
                        **kwargs)

import glob
import os
import yaml

DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "presets")


def list_presets():
    out = {}
    for p in sorted(glob.glob(os.path.join(DIR, "*.yaml"))):
        d = yaml.safe_load(open(p))
        out[os.path.basename(p)[:-5]] = d
    return out


def load(name):
    return list_presets()[name]

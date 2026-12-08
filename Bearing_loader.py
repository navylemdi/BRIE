import yaml
from pathlib import Path
from Material import Material
from Ball import Ball
from Raceway import Raceway
from Bearing import Bearing

CONFIG_PATH = Path(__file__).parent / "Database_bearing.yaml"

def load_bearings_config():
    with open(CONFIG_PATH, 'r') as f:
        return yaml.safe_load(f)

def create_bearing(name: str = "default"):
    """Factory function to create a bearing from YAML config"""
    config = load_bearings_config()["bearings"]

    if name not in config:
        raise ValueError(f"Bearing '{name}' not found in config. Available: {list(config.keys())}")

    cfg = config[name]

    ball = Ball(Material(cfg["ball"]["material"]), cfg["ball"]["diameter"])
    inner = Raceway(
        Material(cfg["inner"]["material"]),
        cfg["inner"]["type"],
        cfg["inner"]["r"],
        cfg["inner"]["d"],
        d_fit=cfg["inner"]["d_fit"],
        b=cfg["inner"]["b"],
        ds=cfg["inner"]["ds"]
    )
    outer = Raceway(
        Material(cfg["outer"]["material"]),
        cfg["outer"]["type"],
        cfg["outer"]["r"],
        cfg["outer"]["d"],
        d_fit=cfg["outer"]["d_fit"],
        b=cfg["outer"]["b"],
        ds=cfg["outer"]["ds"]
    )
    return Bearing(outer, inner, ball, Z=cfg["Z"], Pd = cfg['Pd'], dm=cfg['dm'], alpha0=cfg['alpha0'])
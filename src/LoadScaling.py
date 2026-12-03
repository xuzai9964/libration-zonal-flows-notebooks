import os

import numpy as np
import yaml

# data/ folder at the repository root, independent of the working directory
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")


class PositionScaling:
    """
    Position scaling class for YAML configuration data
    """

    def __init__(self, config_data):
        # Handle uphi scaling
        uphi = config_data.get("uphi", {})
        self.uphisr = self._safe_eval(uphi.get("r_scaling"))
        self.uphisf = self._safe_eval(uphi.get("f_scaling"))
        self.uphisrstr = str(uphi.get("r_scaling", ""))
        self.uphisfstr = str(uphi.get("f_scaling", ""))

        # Handle ur scaling
        ur = config_data.get("ur", {})
        self.ursr = self._safe_eval(ur.get("r_scaling"))
        self.ursf = self._safe_eval(ur.get("f_scaling"))
        self.ursrstr = (
            str(ur.get("r_scaling", "")) if ur.get("r_scaling") is not None else ""
        )
        self.ursfstr = (
            str(ur.get("f_scaling", "")) if ur.get("f_scaling") is not None else ""
        )

        # Handle uz scaling
        uz = config_data.get("uz", {})
        self.uzsr = self._safe_eval(uz.get("r_scaling"))
        self.uzsf = self._safe_eval(uz.get("f_scaling"))
        self.uzsrstr = (
            str(uz.get("r_scaling", "")) if uz.get("r_scaling") is not None else ""
        )
        self.uzsfstr = (
            str(uz.get("f_scaling", "")) if uz.get("f_scaling") is not None else ""
        )

    def _safe_eval(self, value_str):
        """
        Returns NaN for None or empty strings
        """
        if value_str is None or value_str == "":
            return np.nan

        try:
            # Handle string "0" case
            if value_str == "0":
                return 0.0
            # Evaluate fractions and other expressions
            return float(eval(value_str))
        except:
            return np.nan


class Scaling:
    """
    Main scaling class that holds all position scaling objects
    """

    def __init__(self):
        pass


def load_scaling(yaml_path=os.path.join(DATA_DIR, "cutscaling.yaml")):
    """
    Load scaling parameters from YAML file

    Args:
        yaml_path (str): Path to the YAML configuration file

    Returns:
        Scaling: Object containing all position scaling configurations
    """
    # Handle different path scenarios
    if os.path.exists(yaml_path):
        path = yaml_path
    elif os.path.exists(yaml_path.replace("../", "")):
        path = yaml_path.replace("../", "")
    else:
        raise FileNotFoundError(f"YAML file not found: {yaml_path}")

    # Load YAML data
    with open(path, "r", encoding="utf-8") as file:
        data = yaml.safe_load(file)

    # Create scaling object
    scaling = Scaling()

    # Process each position
    for position_name, position_data in data.items():
        position_obj = PositionScaling(position_data)
        setattr(scaling, position_name.lower(), position_obj)

    return scaling

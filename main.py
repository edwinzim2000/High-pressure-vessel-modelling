import logging
from pathlib import Path
import commentjson

from design import Design
from plot import plot_vessel_layup

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)

def main():
    # Load config
    config_path = Path("settings.json")
    with open(config_path, "r") as f:
        config = commentjson.load(f)

    # Dummy objects for required arguments
    class Material:
        def __init__(self, config):
            # Minimal composite_virgin object
            class CompositeVirgin:
                pass
            self.composite_virgin = CompositeVirgin()
            mat = config["material"]
            for k, v in mat.items():
                setattr(self.composite_virgin, k, v)

    # Minimal folder_paths
    folder_paths = {
        "result_plot_design": Path("."),
        "database_design_vessel_geometry": Path("."),
        "result_export_design_layup_interp": Path("."),
        "result_export_design_layup_raw": Path("."),
        "result_export_design_vessel_properties": Path("."),
        "result_export_design_analysis_details": Path("."),
    }

    # Minimal plot_content and plot_content_generic
    plot_content = {
        "layup": True,
    }
    plot_content_generic = {
        "plot_format": ["png"]
    }

    # Minimal config_hash and variation_name
    config_hash = "test"
    variation_name = "default"

    # Run design
    design = Design()
    design.define(config)
    material = Material(config)
    design.run(variation_name, config_hash, folder_paths, parallel=False, material=material)

    # Konsole: kompakte Ergebniszeile
    if hasattr(design, "summary"):
        s = design.summary
        print(
            f"[RESULT] {s['name']} | p={s['p_nwp_MPa']} MPa, S={s['S']} | "
            f"V_H2={s['V_hydrogen_L']:.2f} L | m_H2={s['m_hydrogen_kg']:.3f} kg | "
            f"m_vessel={s['m_vessel_kg']:.3f} kg | GD={s['gravim_density_pct']:.2f} %"
        )

    # Plot vessel layup
    plot_vessel_layup(design, folder_paths, plot_content, plot_content_generic, config_hash, variation_name)

if __name__ == "__main__":
    main()

# %% imports
from pathlib import Path
import subprocess
import sys
from config import repo
from scow.logging_utils import configure_script_logging

scripts = [
    "01_spatial_data.py",
    "02_estimate_wtp.py",
    "03_postprocess_wtp.py",
    "04_optimal_siting.py",
    "05_postprocess_sites.py",
]

if any(option.startswith("--output-label") for option in sys.argv[1:]):
    sys.exit("Later stages read the unlabelled results. Use --output-label with 02_estimate_wtp.py only.")

logger = configure_script_logging("run")

for script in scripts:
    logger.info("Launching %s", script)
    options = sys.argv[1:] if script == "02_estimate_wtp.py" else []  # for example --method mnl_logitr
    subprocess.run([sys.executable, str(Path(repo) / script), *options], check=True)
    logger.info("Completed %s", script)

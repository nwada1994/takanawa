import sys
from pathlib import Path

# shared helpers in tests/unit (not a package)
sys.path.insert(0, str(Path(__file__).parent / "unit"))
sys.path.insert(0, str(Path(__file__).parent / "shelxl"))

"""Run all research and library checks from any directory with the standard library."""
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    root = Path(__file__).resolve().parent
    for folder in ("gambling", "ordinalization", "ordinalization/subranges"):
        print(f"\n{folder}", flush=True)
        subprocess.run([sys.executable, str(root / folder / "check.py")], check=True)

    print("\nPython library", flush=True)
    subprocess.run([sys.executable, "-m", "unittest", "discover", "-s", "tests"],
                   cwd=root, check=True)

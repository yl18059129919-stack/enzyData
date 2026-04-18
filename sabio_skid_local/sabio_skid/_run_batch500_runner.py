import sys
import importlib.util
from pathlib import Path

script = Path(r"C:\Users\YangLu\Desktop\data scraping\build_skid_literature_completion.py")
spec = importlib.util.spec_from_file_location("skid_runner", script)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
sys.argv = [str(script), "--batch_size", "500"]
mod.main()
Path(r"C:\Users\YangLu\Desktop\data scraping\_runner_done.txt").write_text("done", encoding="utf-8")

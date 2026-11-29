from pathlib import Path
from jupyter_core.paths import jupyter_config_dir

c = get_config()
c.PDFExporter.template_file = str(Path(jupyter_config_dir()) / "unicode-mono.tex.j2")

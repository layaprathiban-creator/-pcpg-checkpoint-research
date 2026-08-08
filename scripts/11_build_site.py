"""
Step 11: Assemble the final, self-contained site/index.html.

Takes docs/index.template.html (the editable source) and docs/data.json
(produced by 10_export_web_data.py) and inlines the JSON into the
<script id="report-data"> block, so the shipped page needs no fetch()
call at all - it works the same opened locally (file://), on GitHub
Pages, or in any static preview.

Re-run this after editing the template or re-running the export step.
"""
import pathlib

site_dir = pathlib.Path("../docs")
template = (site_dir / "index.template.html").read_text(encoding="utf-8")
data_json = (site_dir / "data.json").read_text(encoding="utf-8")

output = template.replace("__REPORT_DATA_JSON__", data_json)
(site_dir / "index.html").write_text(output, encoding="utf-8")

print(f"Wrote {site_dir / 'index.html'} ({len(output)} chars)")

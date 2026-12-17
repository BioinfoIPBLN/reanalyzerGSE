#!/bin/bash

path=$1
project_name=$2
options_file=$3

final_dir_name=$(basename $(find $path -maxdepth 1 -type d \( -name "final_results_reanalysis0_*" -o -name "final_results_reanalysis0" \) | head -1) 2>/dev/null)

if [ -z "$final_dir_name" ]; then
	echo "WARNING: Could not find final_results_reanalysis0 directory in $path. Sphinx report may be incomplete."
	final_dir_name="final_results_reanalysis0"
fi

mkdir -p $path/sphinx_report; cd $path/sphinx_report 


######### Sphinx quickstart
sphinx-quickstart -a $(echo $(whoami)_reanalyzerGSE) -l en -p $project_name -r "" --no-sep &> sphinx.log


######### Modify conf.py
sed -i "s,html_theme =.*,html_theme = 'sphinxdoc',g" conf.py

rnaseqqc_links=""
bamqc_links=""
multibamqc_group_links=""
for aligner_dir in "$path/miARma_out0"/*_results; do
    if [ -d "$aligner_dir/rnaseqqc_results" ]; then
        for qrep in "$aligner_dir/rnaseqqc_results"/*/qualimapReport.html; do
            if [ -f "$qrep" ]; then
                sample_name=$(basename $(dirname "$qrep"))
                display_name=$(echo "$sample_name" | sed -E 's/_(hisat2|STAR)\.bam//')
                rnaseqqc_links="${rnaseqqc_links}   <a href=\"rnaseqqc_results/${sample_name}/qualimapReport.html\" target=\"_blank\">Click to open RNASeq QC for ${display_name}</a><br>
"
            fi
        done
    fi
    if [ -d "$aligner_dir/bamqc_results" ]; then
        for qrep in "$aligner_dir/bamqc_results"/*/qualimapReport.html; do
            if [ -f "$qrep" ]; then
                sample_name=$(basename $(dirname "$qrep"))
                display_name=$(echo "$sample_name" | sed -E 's/_(hisat2|STAR)\.bam//')
                bamqc_links="${bamqc_links}   <a href=\"bamqc_results/${sample_name}/qualimapReport.html\" target=\"_blank\">Click to open BAM QC for ${display_name}</a><br>
"
            fi
        done
    fi
    for qrep in "$aligner_dir"/multibamqc_by_group/multibamqc_*/multisampleBamQcReport.html; do
        if [ -f "$qrep" ]; then
            group_dir=$(basename $(dirname "$qrep"))
            multibamqc_group_links="${multibamqc_group_links}   <a href=\"${group_dir}/multisampleBamQcReport.html\" target=\"_blank\">Click to open Multi-sample BAM QC by Qualimap for genome group ${group_dir#multibamqc_}</a><br>
"
        fi
    done
done

echo -e "\n
import glob
import os

html_extra_path = [
    \"../multiqc_out\",
    \"../${final_dir_name}/QC_and_others\",
    \"../${final_dir_name}/QC_and_others/qualimap_rnaseqqc_results\",
    \"../${final_dir_name}/DGE\",
    \"../${final_dir_name}\",
    \"aligner_qc\"
]
html_extra_path.extend(glob.glob(\"../miARma_out0/*_results/multibamqc_results\"))
html_extra_path.extend(glob.glob(\"../miARma_out0/*_results/multibamqc_by_group\"))
html_extra_path.extend(glob.glob(\"../preliminar_rrna_qc\"))
html_extra_path = [os.path.abspath(p) for p in html_extra_path if os.path.exists(p)]
exclude_patterns = exclude_patterns + [\"aligner_qc\"]

html_static_path = [\"_static\"]
html_js_files = [\"rgse_fold.js\"]
html_css_files = [\"rgse_fold.css\"]
" >> conf.py

rm -rf aligner_qc; mkdir -p aligner_qc
for aligner_dir in "$path/miARma_out0"/*_results; do
	for qc_sub in rnaseqqc_results bamqc_results; do
		for qc_entry in "$aligner_dir/$qc_sub"/*; do
			if [ -e "$qc_entry" ]; then
				mkdir -p "aligner_qc/$qc_sub"
				ln -sfn "$(readlink -f "$qc_entry")" "aligner_qc/$qc_sub/$(basename "$qc_entry")"
			fi
		done
	done
done

mkdir -p _static
cat > _static/rgse_fold.js <<'FOLDJS'
(function () {
  function fold(el, head) {
    var body = document.createElement("div");
    body.className = "rgse-fold-body";
    while (head.nextSibling) body.appendChild(head.nextSibling);
    el.appendChild(body);
    el.classList.add("rgse-foldable");
    if (/^H2$/.test(head.tagName)) el.classList.add("rgse-fold-top");
    head.classList.add("rgse-fold-head");
    head.addEventListener("click", function (e) {
      if (e.target.closest("a")) return;
      el.classList.toggle("rgse-folded");
    });
  }
  function openTo(id) {
    var t = id ? document.getElementById(id) : null;
    for (; t; t = t.parentElement) if (t.classList) t.classList.remove("rgse-folded");
  }
  function hashId(href) {
    var i = href.indexOf("#");
    return i < 0 ? "" : decodeURIComponent(href.slice(i + 1));
  }
  document.addEventListener("DOMContentLoaded", function () {
    var root = document.querySelector("div.body") || document.body;
    root.querySelectorAll("section, div.section").forEach(function (sec) {
      var head = Array.prototype.find.call(sec.children, function (c) { return /^H[2-6]$/.test(c.tagName); });
      if (head) fold(sec, head);
    });
    root.querySelectorAll("div.rgse-fold").forEach(function (blk) {
      if (!blk.firstElementChild) return;
      fold(blk, blk.firstElementChild);
      if (blk.classList.contains("rgse-fold-closed")) blk.classList.add("rgse-folded");
    });
    var first = root.querySelector(".rgse-foldable");
    if (first) {
      var bar = document.createElement("div");
      bar.className = "rgse-fold-bar";
      [["Collapse all sections", ".rgse-fold-top", true], ["Expand all", ".rgse-foldable", false]].forEach(function (b) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.textContent = b[0];
        btn.addEventListener("click", function () {
          root.querySelectorAll(b[1]).forEach(function (el) { el.classList.toggle("rgse-folded", b[2]); });
        });
        bar.appendChild(btn);
      });
      first.parentNode.insertBefore(bar, first);
    }
    document.addEventListener("click", function (e) {
      var a = e.target.closest ? e.target.closest("a[href*='#']") : null;
      if (a && (a.getAttribute("href").charAt(0) === "#" || a.pathname === location.pathname)) openTo(hashId(a.getAttribute("href")));
    });
    window.addEventListener("hashchange", function () { openTo(hashId(location.hash)); });
    openTo(hashId(location.hash));
  });
})();
FOLDJS
cat > _static/rgse_fold.css <<'FOLDCSS'
.rgse-fold-head { cursor: pointer; }
.rgse-fold-head::before { content: "\25BE"; display: inline-block; width: 1.1em; color: #7a7a7a; }
.rgse-folded > .rgse-fold-head::before { content: "\25B8"; }
.rgse-folded > .rgse-fold-body { display: none; }
.rgse-fold-bar { margin: 0 0 14px; }
.rgse-fold-bar button { margin-right: 6px; padding: 2px 10px; font-size: 12px; cursor: pointer; }
@media print {
  .rgse-folded > .rgse-fold-body { display: block; }
  .rgse-fold-bar { display: none; }
}
FOLDCSS

echo -e "\n
from docutils import nodes
from sphinx.util.docutils import SphinxDirective
import os
import fnmatch
import pandas as pd  # Requires pandas for easy CSV processing


class IncludeMatchingFiles(SphinxDirective):
    required_arguments = 1  # The file pattern is required
    optional_arguments = 2  # Directory and optional mode (e.g., \"degs\")
    has_content = False

    def run(self):
        # Handle arguments
        pattern = self.arguments[0]
        directory = self.arguments[1] if len(self.arguments) > 1 else \".\"
        mode = self.arguments[2] if len(self.arguments) > 2 else None

        # Resolve the path relative to the sphinx_report build directory, not the absolute system path
        directory = os.path.normpath(os.path.join(os.getcwd(), directory))

        # Check if the directory exists
        if not os.path.isdir(directory):
            error_node = nodes.paragraph(text=f\"Directory does not exist: {directory}\")
            return [error_node]

        # Search for files matching the pattern
        all_files = os.listdir(directory)
        matched_files = [file for file in all_files if fnmatch.fnmatch(file, pattern)]

        # If matching files are empty, str error without absolute path
        if not matched_files:
            original_dir = self.arguments[1] if len(self.arguments) > 1 else \".\"
            warning_node = nodes.paragraph(text=f\"No files match the pattern: {pattern} in {original_dir}\")
            return [warning_node]

        file_nodes = []
        for file in matched_files:
            # Ignore files containing \"annotation\" or \"Gene_IDs\" or \"fdr\" or \"pval\" or
            # \"logpos\"/\"logneg\" or \"merged\". The _pval_05 / _fdr_05 / _logpos / _logneg
            # files are headerless intermediate DEG subsets (written by
            # R_clusterProfiler_enrichr.R); re-reading them via header=0 corrupts the count
            # and just duplicates the per-comparison block, so only the canonical
            # DGE_analysis_compN.txt is displayed.
            if (\"annotation\" in file or \"Gene_IDs\" in file or \"fdr\" in file or
                \"pval\" in file or \"logpos\" in file or \"logneg\" in file or \"merged\" in file):
                continue

            file_path = os.path.join(directory, file)
            if pattern.endswith(\".pdf\"):
                file_nodes.extend(self.process_pdf(file_path, file))
            elif mode == \"degs\":
                file_nodes.extend(self.process_degs(file_path, file))
            else:
                file_nodes.extend(self.process_text(file_path, file))

        return file_nodes

    def process_pdf(self, file_path, file_name):
        \"\"\"Provide a clickable link to open/download the PDF file.\"\"\"
        try:
            caption_node = nodes.paragraph(text=f\"Found {file_name}:\")
            link_html = f\"<a href=\\\"{file_name}\\\" target=\\\"_blank\\\">Open PDF</a>\"
            raw_node = nodes.raw(\"\", link_html, format=\"html\")
            return [caption_node, raw_node]
        except Exception as e:
            return [nodes.paragraph(text=f\"Error processing PDF file {file_name}: {e}\")]

    def process_degs(self, file_path, file_name):
        \"\"\"Process the file in DEGs mode.\"\"\"
        deg_nodes = []

        try:
            # Read the file as a tab-separated file and use the first row as header
            data = pd.read_csv(file_path, sep=\"\\\t\", header=0)

            comparison = \"\"
            lfc_name = next((str(c) for c in data.columns if str(c).startswith(\"logFC\")), \"\")
            if lfc_name:
                comparison = \" vs \".join(p[2:] if p.startswith(\"__\") else p for p in lfc_name[len(\"logFC\"):].split(\"__VS__\"))

            # Resolve the logFC and significance columns by header name rather than by
            # fixed position, so the counts are correct whatever the table layout
            # (main DGE tables carry PValue at col 6 and FDR at col 7; other tools name
            # the adjusted p-value adj.P.Val or padj).
            lfc_col = next((i for i, c in enumerate(data.columns) if str(c).startswith(\"logFC\")), 2)
            thresh_col = next((i for i, c in enumerate(data.columns) if str(c) in (\"FDR\", \"adj.P.Val\", \"padj\")), 6)

            # Ensure numeric conversion of the logFC and significance columns
            data.iloc[:, lfc_col] = pd.to_numeric(data.iloc[:, lfc_col], errors=\"coerce\")
            data.iloc[:, thresh_col] = pd.to_numeric(data.iloc[:, thresh_col], errors=\"coerce\")

            # Drop rows with invalid numeric values in either column
            data = data.dropna(subset=[data.columns[lfc_col], data.columns[thresh_col]])

            # Filter rows where the (FDR) significance column < 0.05
            degs_filtered = data[data.iloc[:, thresh_col] < 0.05]

            # Up-regulated DEGs (logFC > 0) / down-regulated DEGs (logFC < 0)
            degs_up = degs_filtered[degs_filtered.iloc[:, lfc_col] > 0]
            num_degs_up = len(degs_up)

            degs_down = degs_filtered[degs_filtered.iloc[:, lfc_col] < 0]
            num_degs_down = len(degs_down)

            # Top 10 in EACH sense, taken from the separated up/down sets so an
            # empty sense stays empty. (Previously head(10)+tail(10) of the
            # combined set overlapped when there were < 20 DEGs, duplicating the
            # same rows for both senses, e.g. 2 up / 0 down shown as 2+2.)
            top_down = degs_down.sort_values(by=data.columns[lfc_col]).head(10)
            top_up   = degs_up.sort_values(by=data.columns[lfc_col]).tail(10)
            head_tail_degs = pd.concat([top_down, top_up])

            # Add information to nodes
            caption_node = nodes.paragraph()
            strong_node = nodes.strong(text=f\"Contents of {file_name} ({comparison}):\" if comparison else f\"Contents of {file_name}:\")
            caption_node += strong_node
            deg_nodes.append(caption_node)

            deg_nodes.append(nodes.paragraph(text=f\"{num_degs_up} DEGs up\"))
            deg_nodes.append(nodes.paragraph(text=f\"{num_degs_down} DEGs down\"))
            deg_nodes.append(nodes.paragraph(text=f\"Total number of DEGs: {num_degs_up + num_degs_down}\"))
            deg_nodes.append(nodes.paragraph(text=f\"Top 10 DEGs in each sense:\"))

            literal_node = nodes.literal_block()
            literal_node['language'] = \"text\"
            literal_node += nodes.Text(head_tail_degs.to_string(index=False, header=True))
            deg_nodes.append(literal_node)

            # Add a download link (HTML)
            xlsx_name = os.path.splitext(file_name)[0] + \".xlsx\"
            xlsx_path = os.path.join(os.path.dirname(file_path), xlsx_name)
            xlsx_link = f' (<a href=\"{xlsx_name}\" download=\"{xlsx_name}\">xlsx version</a>)' if os.path.exists(xlsx_path) else \"\"
            download_html = f'<p><a href=\"{file_name}\" download=\"{file_name}\" class=\"btn btn-primary\">Download {file_name}</a>{xlsx_link}</p>'
            raw_node = nodes.raw(\"\", download_html, format=\"html\")
            deg_nodes.append(raw_node)

            # --- Extract top 10 from merged annotated file if exists ---
            base_name = os.path.splitext(file_name)[0]
            # Assumes format: DGE_analysis_compX_merged_RPKM.txt or similar
            merged_pattern = os.path.join(os.path.dirname(file_path), f\"{base_name}_merged_*.txt\")
            merged_files = glob.glob(merged_pattern)
            
            if merged_files:
                # Prefer TPM for the table preview, if multiple, else just take the first
                preview_file_path = next((f for f in merged_files if \"TPM\" in f), merged_files[0])
                try:
                    merged_data = pd.read_csv(preview_file_path, sep=\"\\\t\", header=0)
                    
                    # Usually logFC is col 2, FDR is col 5, but let's dynamically find them if possible
                    logfc_col_idx = 2
                    padj_col_idx = 5
                    for i, col in enumerate(merged_data.columns):
                        if \"logFC\" in col or \"log2FoldChange\" in col:
                            logfc_col_idx = i
                        elif \"FDR\" in col or \"padj\" in col or \"P.Value\" in col or \"pvalue\" in col:
                            padj_col_idx = i

                    merged_data.iloc[:, logfc_col_idx] = pd.to_numeric(merged_data.iloc[:, logfc_col_idx], errors=\"coerce\")
                    merged_data.iloc[:, padj_col_idx] = pd.to_numeric(merged_data.iloc[:, padj_col_idx], errors=\"coerce\")
                    merged_data = merged_data.dropna(subset=[merged_data.columns[logfc_col_idx], merged_data.columns[padj_col_idx]])
                    
                    merged_degs_filtered = merged_data[merged_data.iloc[:, padj_col_idx] < 0.05]
                    merged_lfc = merged_data.columns[logfc_col_idx]
                    # Top 10 per sense from the separated up/down sets (see note above).
                    merged_down = merged_degs_filtered[merged_degs_filtered.iloc[:, logfc_col_idx] < 0].sort_values(by=merged_lfc).head(10)
                    merged_up   = merged_degs_filtered[merged_degs_filtered.iloc[:, logfc_col_idx] > 0].sort_values(by=merged_lfc).tail(10)
                    merged_head_tail = pd.concat([merged_down, merged_up])

                    # Determine which expression type is being previewed
                    preview_basename = os.path.basename(preview_file_path)
                    if \"RPKM\" in preview_basename:
                        expr_type = \"RPKM\"
                    elif \"TPM\" in preview_basename:
                        expr_type = \"TPM\"
                    elif \"CPM\" in preview_basename:
                        expr_type = \"CPM\"
                    else:
                        expr_type = \"expression\"
                    deg_nodes.append(nodes.paragraph(text=f\"Top 10 DEGs in each sense (with annotation, {expr_type} expression values):\"))
                    merged_literal_node = nodes.literal_block()
                    merged_literal_node['language'] = \"text\"
                    merged_literal_node += nodes.Text(merged_head_tail.to_string(index=False, header=True))
                    deg_nodes.append(merged_literal_node)

                    # Add download link for all merged files
                    for m_file_path in sorted(merged_files):
                        m_file_name = os.path.basename(m_file_path)
                        m_xlsx_name = os.path.splitext(m_file_name)[0] + \".xlsx\"
                        m_xlsx_path = os.path.join(os.path.dirname(m_file_path), m_xlsx_name)
                        m_xlsx_link = f' (<a href=\"{m_xlsx_name}\" download=\"{m_xlsx_name}\">xlsx version</a>)' if os.path.exists(m_xlsx_path) else \"\"
                        m_download_html = f'<p><a href=\"{m_file_name}\" download=\"{m_file_name}\" class=\"btn btn-primary\">Download {m_file_name}</a>{m_xlsx_link}</p>'
                        deg_nodes.append(nodes.raw(\"\", m_download_html, format=\"html\"))

                except Exception as e:
                    deg_nodes.append(nodes.paragraph(text=f\"Error processing merged DEGs from {preview_file_path}: {e}\"))

            # Nominal p-value footer from the headerless DGE_analysis_compX_pval_05.txt
            # intermediate (gene_id, len, logFC at col 3, ...), written by R_clusterProfiler_enrichr.R.
            pval_base = os.path.splitext(file_name)[0] + \"_pval_05.txt\"
            pval_path = os.path.join(os.path.dirname(file_path), pval_base)
            if os.path.isfile(pval_path):
                try:
                    pv = pd.read_csv(pval_path, sep=\"\\t\", header=None)
                    pv[2] = pd.to_numeric(pv[2], errors=\"coerce\")
                    pv = pv.dropna(subset=[2])
                    _n_up = int((pv[2] > 0).sum())
                    _n_dn = int((pv[2] < 0).sum())
                    deg_nodes.append(nodes.paragraph(text=f\"Nominal p-value: {_n_up} DEGs up\"))
                    deg_nodes.append(nodes.paragraph(text=f\"{_n_dn} DEGs down\"))
                    deg_nodes.append(nodes.paragraph(text=f\"Total number of DEGs (nominal p): {_n_up + _n_dn}\"))
                except Exception as e:
                    deg_nodes.append(nodes.paragraph(text=f\"Error reading nominal p-value file {pval_base}: {e}\"))

        except Exception as e:
            error_node = nodes.paragraph(text=f\"Error processing DEGs in {file_name}: {e}\")
            deg_nodes.append(error_node)

        # Per-comparison AI insight box, shown at the END of THIS comparison's
        # subsection so each 'Contents of ...' block gets its own box (rather than
        # all boxes collected together at the end of the DEGs section). The box was
        # pre-rendered to <comp>.ai_insight.html by sphinx_report.sh (reusing the
        # same ai_box() styling as the design/counts boxes).
        try:
            ai_html = os.path.join(os.path.dirname(file_path),
                                   os.path.splitext(file_name)[0] + \".ai_insight.html\")
            if os.path.isfile(ai_html):
                with open(ai_html, encoding=\"utf-8\", errors=\"replace\") as _fh:
                    _box = _fh.read().strip()
                if _box:
                    deg_nodes.append(nodes.raw(\"\", _box, format=\"html\"))
        except Exception:
            pass

        block = nodes.container(classes=[\"rgse-fold\"])
        block.extend(deg_nodes)
        return [block]

    def process_text(self, file_path, file_name):
        \"\"\"Process text files.\"\"\"
        try:
            literal_node = nodes.literal_block()
            literal_node['language'] = \"text\"
            with open(file_path, \"r\") as f:
                literal_node += nodes.Text(f.read())

            caption_node = nodes.paragraph()
            strong_node = nodes.strong(text=f\"Contents of {file_name}:\")
            caption_node += strong_node

            return [caption_node, literal_node]
        except Exception as e:
            return [nodes.paragraph(text=f\"Error processing text file {file_name}: {e}\")]


def setup(app):
    app.add_directive(\"include_matching_files\", IncludeMatchingFiles)
" >> conf.py


######### Optional AI insight boxes (scripts/llm_insight.py wrote *.ai_insight.md
######### into the DGE dir when -llm_endpoint + ai_insights were enabled). Convert
######### each to a single-line HTML <div> and wrap it in a `.. raw:: html` block;
######### the variables stay empty (nothing shown) when no insight files exist.
ai_box() {   # $1 = *.ai_insight.md -> single-line HTML div on stdout (nothing if absent/empty)
	[ -f "$1" ] || return 0
	python3 - "$1" <<'PYEOF'
import sys, html, re
try:
    lines=[l.rstrip("\n") for l in open(sys.argv[1],encoding="utf-8",errors="replace")]
except Exception:
    sys.exit(0)
lines=[l for l in lines if l.strip()]
if not lines: sys.exit(0)
def conv(s):
    s=html.escape(s)                       # escapes & < > " ' -> no quote survives into the RST
    s=re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s=re.sub(r"`(.+?)`", r"<code>\1</code>", s)
    return s
stamp=conv(lines[0]); body="".join("<p style='margin:4px 0;'>%s</p>"%conv(l) for l in lines[1:])
print("<div style='background:#eef6ff;border-left:5px solid #4a90d9;padding:10px 14px;margin:12px 0;"
      "border-radius:4px;font-size:13px;'><div style='color:#5a6b7b;font-size:11px;margin-bottom:6px;'>"
      "\U0001f916 %s</div>%s</div>" % (stamp, body))
PYEOF
}
ai_rst() { local box; box=$(ai_box "$1"); [ -n "$box" ] || return 0; printf '\n.. raw:: html\n\n   %s\n' "$box"; }
capping_notes_rst() {
	local f="$1"
	[ -s "$f" ] || return 0
	printf '\n.. note::\n\n   Some analyses below were computed on a subset of the input genes, because the\n   external tool or API refuses lists above a fixed size. The genes kept are the\n   most significant ones (lowest FDR); the rest were not submitted.\n\n'
	sort -u "$f" | awk -F'\t' '{printf "   * %s, %s: kept the %s most significant of %s genes (%s).\n", $1, $2, $3, $4, $5}'
	printf '\n'
}
ai_design_rst=$(ai_rst "$path/$final_dir_name/DGE/study_design.ai_insight.md")
ai_counts_rst=$(ai_rst "$path/$final_dir_name/DGE/counts.ai_insight.md")
# Per-comparison DEG insight boxes are injected per-subsection inside process_degs()
# (conf.py, below), so each appears at the end of its own "Contents of ..." block
# rather than all together at the end of the DEGs section. Pre-render each one to a
# ready HTML file that conf.py embeds verbatim (same styling as the boxes above).
for aif in "$path/$final_dir_name/DGE/"DGE_analysis_comp*.ai_insight.md; do
	[ -e "$aif" ] || continue
	case "$aif" in *".enrichment_ai_insight.md") continue ;; esac   # those go in the enrichment report
	aibox=$(ai_box "$aif")
	[ -n "$aibox" ] && printf '%s\n' "$aibox" > "${aif%.md}.html"
done


######### Alignment summary section (scripts/show_alignment_stats.py wrote
######### reads_study_info/alignment_summary.tsv at the end of step 3b, the same table it
######### printed to the terminal). Stays empty when no aligner log was parsed.
align_tsv="$path/reads_study_info/alignment_summary.tsv"
align_section_rst=""
if [ -s "$align_tsv" ]; then
	align_aligner=""
	for _ad in "$path/miARma_out0"/*_results; do
		case "$(basename "$_ad")" in
			hisat2_results) align_aligner="HISAT2" ;;
			star_results) align_aligner="STAR" ;;
			kallisto_results) align_aligner="Kallisto" ;;
		esac
	done
	align_tmp=$(mktemp)
	{
		printf '\n\nAlignment summary per sample\n'
		printf -- '------------------------------------------------------------------------------------\n'
		python3 - "$align_tsv" "$align_aligner" "$final_dir_name" <<'ALIGNPY'
import csv, sys

tsv, aligner, final_dir = sys.argv[1], sys.argv[2], sys.argv[3]
rows = list(csv.DictReader(open(tsv), delimiter="\t"))
total = next((r for r in rows if r["Sample"] == "TOTAL_MEAN"), None)
rows = [r for r in rows if r["Sample"] != "TOTAL_MEAN"]
if not rows:
    sys.exit(0)


def num(v):
    try:
        return f"{int(float(v)):,}"
    except (TypeError, ValueError):
        return v or "-"


def pct(v):
    try:
        return f"{float(v):.2f}%"
    except (TypeError, ValueError):
        return v or "-"


def rate(r):
    try:
        return float(r["Overall_Rate_Pct"])
    except (TypeError, ValueError):
        return -1.0


def fval(r, key):
    try:
        return float(r.get(key) or "")
    except ValueError:
        return None


has_bam = any(fval(r, "BAM_FASTQ_Pct") is not None for r in rows)
checked = [fval(r, "BAM_Expected_Pct") for r in rows if fval(r, "BAM_Expected_Pct") is not None]
aligned_only = bool(checked) and all(e < 100 for e in checked)
off = [r for r in rows if r.get("BAM_Check", "") not in ("", "ok", "not checked")]

who = f" by {aligner}" if aligner else ""
print(f"Reads aligned{who} for each of the {len(rows)} sample(s). 'Uniquely mapped' and "
      f"'multi-mapped' are given both as counts and as a percentage of that sample's input reads; "
      f"the overall rate is the two added together. This is the same table printed to the terminal "
      f"at the end of the alignment step.")
if has_bam:
    expect = ("The BAM files hold the aligned reads only, so it should match the share of reads aligned."
              if aligned_only else "It should be 100%, as the BAM files keep the unaligned reads too.")
    print(f"\n'BAM/FASTQ' is the number of reads in the sample's BAM file as a percentage of the reads in "
          f"its FASTQ file (R1 for paired-end data, as counted by FastQC). {expect}")

print("\n.. list-table:: Alignment summary")
print("   :header-rows: 1")
print("   :widths: " + ("22 13 19 19 12 12\n" if has_bam else "24 14 20 20 12\n"))
hdr = ["Sample", "Input reads", "Uniquely mapped", "Multi-mapped", "Overall rate"] + (["BAM/FASTQ"] if has_bam else [])
print("   * - " + hdr[0])
for c in hdr[1:]:
    print("     - " + c)
for r in sorted(rows, key=lambda x: x["Sample"]):
    print("   * - " + r["Sample"])
    cells = [num(r["Total_Reads"]),
             f'{num(r["Uniquely_Mapped_Reads"])} ({pct(r["Uniquely_Mapped_Pct"])})',
             f'{num(r["Multi_Mapped_Reads"])} ({pct(r["Multi_Mapped_Pct"])})',
             pct(r["Overall_Rate_Pct"])]
    if has_bam:
        cells.append(pct(r.get("BAM_FASTQ_Pct")) + (" (!)" if r in off else ""))
    for c in cells:
        print("     - " + c)

if total:
    print(f'\n**All samples together**: {num(total["Total_Reads"])} input reads, '
          f'{num(total["Uniquely_Mapped_Reads"])} uniquely mapped ({pct(total["Uniquely_Mapped_Pct"])}), '
          f'{num(total["Multi_Mapped_Reads"])} multi-mapped ({pct(total["Multi_Mapped_Pct"])}), '
          f'mean overall rate {pct(total["Overall_Rate_Pct"])}.')

low = [r["Sample"] for r in rows if 0 <= rate(r) < 40]
mid = [r["Sample"] for r in rows if 40 <= rate(r) < 70]
if low:
    print(f'\n.. warning::\n\n   Overall alignment rate below 40% in: {", ".join(sorted(low))}. '
          f'That usually points at the wrong reference genome, residual adapters or rRNA/contaminant '
          f'content rather than at the aligner settings.')
elif mid:
    print(f'\n.. note::\n\n   Overall alignment rate between 40% and 70% in: {", ".join(sorted(mid))}. '
          f'Worth a look at the corresponding QC report.')
if off:
    print(f'\n.. warning::\n\n   The BAM files of these samples hold a different number of reads than expected from '
          f'their FASTQ files (more than 1% off): '
          + ", ".join(f'{r["Sample"]} ({pct(r["BAM_FASTQ_Pct"])}, expected {pct(r["BAM_Expected_Pct"])})' for r in sorted(off, key=lambda x: x["Sample"]))
          + '. Reads were lost or added between the FASTQ files and the alignments: check that FastQC and '
          f'the aligner read the same files and that the alignment finished.')

print(f"\nFull table: :download:`alignment_summary.tsv <../reads_study_info/alignment_summary.tsv>`.")
ALIGNPY
		printf '\n.. index:: Alignment\n'
	} > "$align_tmp"
	align_section_rst=$(cat "$align_tmp")
	rm -f "$align_tmp"
fi


######### Optional bibliographic context section (scripts/lit_gather.py wrote
######### literature/status.json plus per-comparison tables when -lit was enabled).
######### Stays empty when the option was off or nothing usable was gathered.
lit_dir="$path/$final_dir_name/DGE/literature"
lit_section_rst=""
if [ -f "$lit_dir/status.json" ]; then
	lit_comps=$(python3 -c "import json,sys; print(' '.join(json.load(open(sys.argv[1]))['usable_comparisons']))" \
		"$lit_dir/status.json" 2>/dev/null)
	if [ -n "$lit_comps" ]; then
		lit_tmp=$(mktemp)
		{
			printf '\n\nBibliographic context\n'
			printf -- '------------------------------------------------------------------------------------\n'
			python3 - "$lit_dir/status.json" <<'PYEOF'
import json, sys
st = json.load(open(sys.argv[1]))
g, p = st.get("genes_per_sense", 5), st.get("papers_per_gene", 5)
print(f"For each comparison, the strongest {g} differentially expressed gene(s) in each direction "
      f"(ranked by FDR) were resolved against NCBI Gene, and up to {p} of their most recent curated "
      f"PubMed references retrieved. Organism used for the lookup: {st.get('organism','?')}.")
PYEOF
			for lit_c in $lit_comps; do
				python3 - "$lit_dir/$lit_c/genes.tsv" "$lit_c" "$lit_dir/status.json" "$final_dir_name" <<'PYEOF'
import csv, json, sys
tsv, comp, statusf, final_dir = sys.argv[1:5]
st = {c["comparison"]: c for c in json.load(open(statusf))["comparisons"]}.get(comp, {})
contrast = (st.get("contrast") or "").replace("__VS__", " vs ").strip("_ ")
title = f"{comp}" + (f" ({contrast})" if contrast else "")
rows = list(csv.DictReader(open(tsv), delimiter="\t"))
print(f"\n.. list-table:: {title}")
print("   :header-rows: 1")
print("   :widths: 20 8 10 12 10 26\n")
hdr = ["Gene", "Sense", "logFC", "FDR", "Papers", "NCBI Gene"]
print("   * - " + hdr[0])
for c in hdr[1:]:
    print("     - " + c)
for r in rows:
    gid = r.get("GeneID", "-")
    url = r.get("PubMed_URL", "")
    link = f"`{gid} <{url}>`_" if url else "not found"
    print("   * - " + r["Gene"])
    for c in (r["Sense"], r["logFC"], r["FDR"], r["Papers_shown"], link):
        print("     - " + c)
print(f"\nFull abstracts for these genes: :file:`{final_dir}/DGE/literature/{comp}/`. "
      f"Gene table: :download:`genes.tsv <../{final_dir}/DGE/literature/{comp}/genes.tsv>`.")
PYEOF
				ai_rst "$path/$final_dir_name/DGE/${lit_c}.literature_ai_insight.md"
			done
			if [ -f "$lit_dir/unresolved.tsv" ]; then
				printf '\nSome identifiers had no NCBI Gene record for this organism and were skipped; they are listed in :download:`unresolved.tsv <../%s/DGE/literature/unresolved.tsv>`.\n' "$final_dir_name"
			fi
			printf '\n.. index:: literature\n'
		} > "$lit_tmp"
		lit_section_rst=$(cat "$lit_tmp")
		rm -f "$lit_tmp"
	fi
fi


######### Optional ENCODE regulatory context section (scripts/encode_regulatory.py wrote
######### encode/status.json plus per-comparison tables when -enc was enabled). Stays empty
######### when the option was off or nothing usable was gathered.
enc_dir="$path/$final_dir_name/DGE/encode"
ortho_dir="$path/$final_dir_name/orthologs_human"
enc_section_rst=""
if [ -f "$enc_dir/status.json" ]; then
	enc_comps=$(python3 -c "import json,sys; print(' '.join(json.load(open(sys.argv[1]))['usable_comparisons']))" \
		"$enc_dir/status.json" 2>/dev/null)
	if [ -n "$enc_comps" ]; then
		enc_tmp=$(mktemp)
		{
			printf '\n\nRegulatory context from ENCODE\n'
			printf -- '------------------------------------------------------------------------------------\n'
			python3 - "$enc_dir/status.json" "$ortho_dir/status.json" "$final_dir_name" <<'ENCPY1'
import json, os, sys
st = json.load(open(sys.argv[1]))
ortho_path, final_dir = sys.argv[2], sys.argv[3]
bios = ", ".join(f"{b['biosample'] or b['accession']} ({b['accession']})" for b in st.get("biosamples", []))
print(f"For each comparison, the strongest {st.get('genes_per_sense', 25)} differentially expressed gene(s) "
      f"in each direction (FDR < {st.get('fdr', 0.05)}) were looked up in ENCODE. Their candidate regulatory "
      f"elements come from the ENCODE-rE2G element-gene links of {bios or 'the requested biosample(s)'}, keeping "
      f"the {st.get('max_elements_per_gene', 10)} highest-scoring element(s) per gene, and the transcription "
      f"factors were taken from the ENCODE TF ChIP-seq experiments with a peak in those elements.")
extra = st.get("extra_assays") or []
if extra:
    print(f"\nThe following further ENCODE assays over the same regions were also recorded: {', '.join(extra)}.")
if not st.get("is_human"):
    line = (f"\nThe organism is {st.get('organism', '?')}, so every gene was first translated to its human "
            f"ortholog.")
    if os.path.isfile(ortho_path):
        o = json.load(open(ortho_path))
        line += (f" Ortholog detection used {o.get('method', '?')} between the {o.get('query_proteins', '?')} "
                 f"protein(s) of the provided proteome and the {o.get('human_proteins', '?')} human reference "
                 f"protein(s), yielding {o.get('pairs', '?')} pair(s) and {o.get('genes_with_ortholog', '?')} "
                 f"gene identifier(s) with a human symbol.")
        line += (f" Full mapping: :download:`gene_to_human.tsv <../{final_dir}/orthologs_human/gene_to_human.tsv>` "
                 f"and :download:`orthologs_human.tsv <../{final_dir}/orthologs_human/orthologs_human.tsv>`.")
    print(line)
print(f"\n{st.get('regions_queried', 0)} distinct genomic region(s) were queried."
      + (" The region list was capped, so only the highest-scoring elements were used;"
         " raise --max-regions in 'encode_args' to widen it." if st.get("regions_truncated") else "")
      + (f" {st['regions_failed']} region(s) could not be fetched and are listed in"
         f" :download:`failed_regions.tsv <../{final_dir}/DGE/encode/failed_regions.tsv>`;"
         " re-running retries only those." if st.get("regions_failed") else ""))
ENCPY1
			for enc_c in $enc_comps; do
				python3 - "$enc_dir/$enc_c/tf_summary.tsv" "$enc_c" "$enc_dir/status.json" "$final_dir_name" <<'ENCPY2'
import csv, json, os, sys
tsv, comp, statusf, final_dir = sys.argv[1:5]
st = {c["comparison"]: c for c in json.load(open(statusf))["comparisons"]}.get(comp, {})
contrast = (st.get("contrast") or "").replace("__VS__", " vs ").strip("_ ")
title = comp + (f" ({contrast})" if contrast else "")
rows = list(csv.DictReader(open(tsv), delimiter="\t"))
top = rows[:25]
print(f"\n.. list-table:: {title}")
print("   :header-rows: 1")
print("   :widths: 14 8 8 8 8 10 20\n")
hdr = ["TF", "Targets", "At promoter", "Elements", "TF is DEG", "TF logFC", "TF FDR"]
print("   * - " + hdr[0])
for c in hdr[1:]:
    print("     - " + c)
for r in top:
    print("   * - " + r["TF"])
    for c in (r["n_target_genes"], r["n_at_promoter"], r["n_elements"],
              r["TF_is_DEG"], r["TF_logFC"] or "-", r["TF_FDR"] or "-"):
        print("     - " + str(c))
print(f"\n{st.get('genes_with_elements', 0)} gene(s) of this comparison have predicted regulatory element(s), "
      f"spanning {st.get('elements', 0)} element(s) and {st.get('tfs', 0)} distinct transcription factor(s), "
      f"{st.get('tf_is_deg', 0)} of which are themselves differentially expressed here"
      + (f" (top {len(top)} of {len(rows)} shown)." if len(rows) > len(top) else "."))
base = f"../{final_dir}/DGE/encode/{comp}"
links = [f":download:`elements.tsv <{base}/elements.tsv>`",
         f":download:`tfs.tsv <{base}/tfs.tsv>`",
         f":download:`tf_summary.tsv <{base}/tf_summary.tsv>`"]
if os.path.isfile(os.path.join(os.path.dirname(tsv), "assays.tsv")):
    links.append(f":download:`assays.tsv <{base}/assays.tsv>`")
print("\nTables: " + ", ".join(links) + ".")
ENCPY2
			done
			if [ -f "$enc_dir/unmapped.tsv" ]; then
				printf '\nSome differentially expressed genes could not be translated to a human gene symbol and were skipped; they are listed in :download:`unmapped.tsv <../%s/DGE/encode/unmapped.tsv>`.\n' "$final_dir_name"
			fi
			printf '\n.. index:: ENCODE\n'
		} > "$enc_tmp"
		enc_section_rst=$(cat "$enc_tmp")
		rm -f "$enc_tmp"
	fi
fi


######### exploreDE files, one per design with comparisons, as RST download links
explorede_files=$(LC_ALL=C ls "$path/$final_dir_name/exploreDE/"*.h5ad 2>/dev/null)
explorede_first=$(basename "$(echo "$explorede_files" | head -1)")
explorede_links=""
for f in $explorede_files; do
	explorede_links="$explorede_links
- :download:\`$(basename "$f") <../$final_dir_name/exploreDE/$(basename "$f")>\`"
done

######### Pipeline timing: turn the raw start/end epoch rows in step_times.tsv into a
######### per-step DURATION table (hh:mm:ss) + a total, indented 3 spaces for an RST
######### code-block. Empty if the file is absent; a step with a start but no end yet
######### (e.g. the report step itself) shows "(in progress)".
timing_block=""
if [ -f "$path/step_times.tsv" ]; then
	timing_block=$(awk -F'\t' -v now="$(date +%s)" '
		$3=="start"{ s[$1]=$2; if(!($1 in seen)){ order[++n]=$1; seen[$1]=1 } }
		$3=="end"  { e[$1]=$2 }
		function hms(d,  h,m,sec){ if(d<0) d=0; h=int(d/3600); m=int((d%3600)/60); sec=d%60; return sprintf("%02d:%02d:%02d",h,m,sec) }
		END{
			w=8; for(i=1;i<=n;i++) if(length(order[i])>w) w=length(order[i])
			printf "   %-*s  %s\n", w, "Step", "Duration (hh:mm:ss)"
			printf "   %-*s  %s\n", w, "----", "-------------------"
			first=""; last=0
			for(i=1;i<=n;i++){
				k=order[i]
				if(first=="" && (k in s)) first=s[k]
				if((k in e) && (k in s)){ d=e[k]-s[k]; if(e[k]>last) last=e[k]; dur=hms(d) }
				else if(k in s){ d=now-s[k]; if(now>last) last=now; dur=hms(d) }
				else dur="N/A"
				printf "   %-*s  %s\n", w, k, dur
			}
			if(first!="" && last>0) printf "   %-*s  %s\n", w, "TOTAL", hms(last-first)
		}' "$path/step_times.tsv")
fi


# Ensure layout and strand info exist at root level
if [ ! -f "$path/library_layout_info.txt" ] && [ -f "$path/reads_study_info/library_layout_info.txt" ]; then
    cp "$path/reads_study_info/library_layout_info.txt" "$path/library_layout_info.txt" 2>/dev/null || true
fi
if [ ! -f "$path/strand_info.txt" ] && [ -f "$path/reads_study_info/strand_info.txt" ]; then
    cp "$path/reads_study_info/strand_info.txt" "$path/strand_info.txt" 2>/dev/null || true
fi

layout_inc=""
if [ -f "$path/library_layout_info.txt" ]; then
    layout_inc=".. literalinclude:: ../library_layout_info.txt"
elif [ -f "$path/reads_study_info/library_layout_info.txt" ]; then
    layout_inc=".. literalinclude:: ../reads_study_info/library_layout_info.txt"
fi

strand_inc=""
if [ -f "$path/strand_info.txt" ]; then
    strand_inc=".. literalinclude:: ../strand_info.txt"
elif [ -f "$path/reads_study_info/strand_info.txt" ]; then
    strand_inc=".. literalinclude:: ../reads_study_info/strand_info.txt"
fi

batch_vec_inc=""
[ -f "$path/reads_study_info/batch_vector.txt" ] && batch_vec_inc=".. literalinclude:: ../reads_study_info/batch_vector.txt"

batch_bio_inc=""
if [ -f "$path/reads_study_info/batch_biological_variables.txt" ]; then
    batch_bio_inc=".. literalinclude:: ../reads_study_info/batch_biological_variables.txt"
elif [ -f "$path/reads_study_info/batch_biological_variable.txt" ]; then
    batch_bio_inc=".. literalinclude:: ../reads_study_info/batch_biological_variable.txt"
fi

covar_inc=""
[ -f "$path/reads_study_info/covariables.txt" ] && covar_inc=".. literalinclude:: ../reads_study_info/covariables.txt"


######### Sample outlier check section (R_qc_figs.R wrote QC_and_others/sample_outliers/
######### sample_outlier_summary_<norm|adjusted>.tsv). Stays empty when the tables are absent.
outlier_section_rst=$(python3 - "$path/$final_dir_name/QC_and_others/sample_outliers" <<'OUTPY'
import csv, os, re, sys

so = sys.argv[1]
variants = [(v, t) for v, t in (("norm", "Normalised counts"), ("adjusted", "Batch-adjusted counts"))
            if os.path.isfile(os.path.join(so, f"sample_outlier_summary_{v}.tsv"))]
if not variants:
    sys.exit(0)

print("\n\nSample outlier check\n" + "-" * 84)
print("For each sample, the median Pearson correlation of its log2-CPM with the other samples of the same "
      "condition, turned into a robust z-score (median and MAD): 'outlier' at z <= -3, 'check' at z <= -2. "
      "The last two columns count the genes at least 2x / 4x above the highest (up) or below the lowest (down) "
      "of the other replicates of the condition, as a pointer to expression outliers; click a count for the "
      "genes. Compare those counts within a condition, since larger conditions give smaller counts. "
      "No sample is removed automatically: use the 'pattern_to_remove' option and re-run to drop one.")
if len(variants) > 1:
    print("\nA sample flagged with the normalised counts only points to a batch effect; one flagged with the "
          "batch-adjusted counts too is an outlier of its own.")


def counts(r, a, b, link):
    if r[a] in ("", "NA"):
        return "-"
    text = f"{r[a]} / {r[b]}"
    return f"`{text} <{link}>`__" if link and (r[a] != "0" or r[b] != "0") else text


for v, title in variants:
    rows = list(csv.DictReader(open(os.path.join(so, f"sample_outlier_summary_{v}.tsv")), delimiter="\t"))
    flagged = [r for r in rows if r["Flag"] in ("outlier", "check")]
    if flagged:
        print(f"\n**{title}**: {len(flagged)} of {len(rows)} samples flagged: "
              + ", ".join(f"{r['Sample']} ({r['Flag']}, z = {r['z_within']})" for r in flagged) + ".")
    else:
        print(f"\n**{title}**: no sample flagged ({len(rows)} samples).")
    small = sorted({r["Condition"] for r in rows if r["Flag"].startswith("not assessable")})
    if small:
        print(f"Conditions with fewer than 3 samples cannot be scored within the condition: {', '.join(small)}.")
    low = [r["Sample"] for r in rows if "low vs all samples" in r["Flag"]]
    if low:
        print(f"Of those, low correlation with all samples: {', '.join(low)}.")

    print(f"\n.. list-table:: {title}")
    print("   :header-rows: 1\n")
    hdr = ["Sample", "Condition", "n", "r within", "z within", "z global", "Flag", "Up 2x / 4x", "Down 2x / 4x"]
    print("   * - " + hdr[0])
    for c in hdr[1:]:
        print("     - " + c)
    for r in rows:
        gfile = f"genes_{v}/" + re.sub(r"[^A-Za-z0-9._-]", "_", r["Sample"]) + "_expression_outliers.tsv"
        link = f"sample_outliers/{gfile}" if os.path.isfile(os.path.join(so, gfile)) else ""
        flag = f"**{r['Flag']}**" if r["Flag"] in ("outlier", "check") else r["Flag"]
        print("   * - " + r["Sample"])
        for c in (r["Condition"], r["n_condition"], r["r_within"], r["z_within"], r["z_global"], flag,
                  counts(r, "Genes_up_2x", "Genes_up_4x", link), counts(r, "Genes_down_2x", "Genes_down_4x", link)):
            print("     - " + (c if c not in ("", "NA") else "-"))
    print(f"\nFull table: `sample_outlier_summary_{v}.tsv <sample_outliers/sample_outlier_summary_{v}.tsv>`__; "
          f"column definitions: `README_sample_outliers_{v}.txt <sample_outliers/README_sample_outliers_{v}.txt>`__.")

print("\n.. index:: Sample outliers")
OUTPY
)


######### Leave-out section (R_leave_out.R wrote DGE/leave_out/ when -leave_out_samples was given).
######### Stays empty when the option was off.
leave_out_section_rst=$(python3 - "$path/$final_dir_name/DGE/leave_out" <<'LOOPY'
import csv, os, re, sys

lo = sys.argv[1]
info_file = os.path.join(lo, "leave_out_info.txt")
if not os.path.isfile(info_file):
    sys.exit(0)
info = dict(l.rstrip("\n").split("=", 1) for l in open(info_file, encoding="utf-8", errors="replace") if "=" in l)

print("\n\nLeave-out analysis\n" + "-" * 84)
print("For comparison only: every result above comes from the main run, which this analysis does not change.")
if info.get("status") != "done":
    print("\n" + info.get("message", "The leave-out runs did not produce results.").replace("*", "\\*"))
    print("\n.. index:: Leave-out")
    sys.exit(0)

samples = info.get("samples", "").replace(",", ", ")
auto = " (flagged 'outlier' or 'check' by the sample outlier check)" if info.get("mode") == "auto" else ""
print(f"The differential expression was repeated without each non-empty combination of {samples}{auto}, "
      f"{info.get('runs', '?')} runs, with the same engine, filter, covariates and comparisons as the main run. "
      "Lost and gained genes are counted against the main run's DEGs (FDR < 0.05); 'r DEGs' is the Pearson "
      "correlation of the logFC with the main run over its DEGs. 'In comparison' tells whether a left-out sample "
      "belongs to one of the two conditions compared; if not, the comparison changes only through the gene "
      "filter, the normalisation and the dispersion estimate. Click a count of DEGs for the run's full table, "
      "or a count of lost or gained genes for the list.")

rows = list(csv.DictReader(open(os.path.join(lo, "leave_out_summary.tsv")), delimiter="\t"))
runs = list(dict.fromkeys((r["Run"], r["Left_out"]) for r in rows))
qc_links = []
for run, left in runs:
    links = [f"`{label} <leave_out/{run}/{f}>`__" for f, label in (("QC_norm.pdf", "normalised"), ("QC_adjusted.pdf", "adjusted"))
             if os.path.isfile(os.path.join(lo, run, f))]
    if links:
        qc_links.append((left, " · ".join(links)))
if qc_links:
    print("\nMDS-PCoA, PCA and hierarchical clustering of the samples left in each run, as in sections 6, 7 and 9 of the main QC PDFs:")
    print("\n.. list-table::")
    print("   :header-rows: 1\n")
    print("   * - Left out\n     - QC figures")
    for left, links in qc_links:
        print("   * - " + left.replace(",", ", "))
        print("     - " + links)

stable = list(csv.DictReader(open(os.path.join(lo, "stable_DEGs_summary.tsv")), delimiter="\t"))
print("\n.. list-table:: DEGs of the main run that stay significant in every leave-out run")
print("   :header-rows: 1\n")
hdr = ["Comparison", "Contrast", "Main-run DEGs", "Runs tested", "Stable DEGs"]
print("   * - " + hdr[0])
for c in hdr[1:]:
    print("     - " + c)
for r in stable:
    f = f"stable_DEGs_{r['Comparison']}.tsv"
    st = r["Stable_DEGs"] or "-"
    if os.path.isfile(os.path.join(lo, f)):
        st = f"`{st} <leave_out/{f}>`__"
    print("   * - " + r["Comparison"])
    for c in (r["Contrast"], r["Main_DEGs"], r["Runs_tested"], st):
        print("     - " + (c or "-"))

stable_by = {r["Comparison"]: r for r in stable}
for comp in dict.fromkeys(r["Comparison"] for r in rows):
    sub = [r for r in rows if r["Comparison"] == comp]
    s = stable_by.get(comp, {})
    print("\n.. container:: rgse-fold rgse-fold-closed\n")
    print(f"   **{comp} ({sub[0]['Contrast']})**: {s.get('Main_DEGs', '?')} DEGs in the main run, "
          f"{s.get('Stable_DEGs') or 0} of them significant in all {s.get('Runs_tested', '?')} runs where the comparison could be tested.\n")
    print("   .. list-table::")
    print("      :header-rows: 1\n")
    hdr = ["Left out", "In comparison", "Samples", "DEGs (up / down)", "Lost", "Gained", "Sign flips", "r all", "r DEGs"]
    print("      * - " + hdr[0])
    for c in hdr[1:]:
        print("        - " + c)
    for r in sub:
        link = f"leave_out/{r['Run']}/{comp}_changes.tsv"
        has = os.path.isfile(os.path.join(lo, r["Run"], f"{comp}_changes.tsv"))
        def cnt(v):
            return f"`{v} <{link}>`__" if has and v not in ("", "0") else (v or "-")
        if r["Status"] == "ok":
            degs = f"{r['DEGs']} ({r['Up']} / {r['Down']})"
            if os.path.isfile(os.path.join(lo, r["Run"], f"{comp}_DE_table.tsv")):
                degs = f"`{degs} <leave_out/{r['Run']}/{comp}_DE_table.tsv>`__"
            samples = r["Samples"] + (f" (fixed BCV {r['Fixed_BCV']})" if r.get("Fixed_BCV") else "")
            cells = (r["In_comparison"], samples, degs, cnt(r["Lost"]), cnt(r["Gained"]),
                     r["Sign_flips"], r["r_logFC_all"] or "-", r["r_logFC_main_DEGs"] or "-")
        else:
            cells = (r["In_comparison"], r["Samples"], r["Status"], "-", "-", "-", "-", "-")
        print("      * - " + r["Left_out"].replace(",", ", "))
        for c in cells:
            print("        - " + c)

print("\nFull tables: `leave_out_summary.tsv <leave_out/leave_out_summary.tsv>`__, "
      "`stable_DEGs_summary.tsv <leave_out/stable_DEGs_summary.tsv>`__; "
      "column definitions: `README_leave_out.txt <leave_out/README_leave_out.txt>`__.")
print("\n.. index:: Leave-out")
LOOPY
)


######### Enrichment by expression level section (R_expression_level_enrichment.R wrote
######### expression_level_enrichment/ when -expression_level_enrichment ran). Stays empty otherwise.
exprlevel_section_rst=$(python3 - "$path/$final_dir_name/expression_level_enrichment" "$final_dir_name" <<'ELPY'
import csv, os, re, sys

d, final_dir = sys.argv[1], sys.argv[2]
info_file = os.path.join(d, "expression_level_info.txt")
if not os.path.isfile(info_file):
    sys.exit(0)
info = dict(l.rstrip("\n").split("=", 1) for l in open(info_file, encoding="utf-8", errors="replace") if "=" in l)


def esc(s):
    s = str(s).replace("\\", "\\\\")
    for c in "*`|":
        s = s.replace(c, "\\" + c)
    return re.sub(r"_(?=\s|$|[,.;:)\]])", r"\\_", s)


print("\n\nFunctional enrichment by expression level\n" + "-" * 84)
why = " It ran because no comparison has DEGs at FDR < 0.05 (expression_level_enrichment: auto)." if info.get("trigger") == "auto" else ""
if info.get("status") != "done":
    print("\nThe enrichment of the genes grouped by expression level was requested but not run: "
          + esc(info.get("message", "see expression_level_enrichment/expression_level_enrichment.log.")) + why)
    print("\n.. index:: Expression level enrichment")
    sys.exit(0)

conds = [c for c in info.get("conditions", "").split(",") if c]
dbs = [x for x in info.get("databases", "").split(",") if x]
db_label = {"GO_BP": "GO BP", "GO_MF": "GO MF", "GO_CC": "GO CC"}
if info.get("universe") == "all":
    bg = "every gene in the annotation (clusterProfiler_universe: all), so functions shared by most expressed genes can come up in every set"
else:
    bg = f"the {info.get('universe_genes', '?')} genes that passed the expression filter and are in the annotation"
source = ("GO, KEGG and Reactome" if info.get("mode") == "orgdb"
          else "the " + " and ".join(sorted({"GO" if x.startswith("GO_") else x for x in dbs})) + " terms of the annotation")
print(f"Over-representation of {source} among the genes grouped by how highly they are expressed in each condition.{why} "
      "The genes that passed the expression filter are split into fifths by their mean log2(TPM + 1) over the samples of each "
      "condition: Very_High is the top fifth, then High, Medium (not tested), Low and Very_Low.")
if len(conds) > 1:
    print("A set ending in _only keeps the genes of that fifth that are at least two fifths away in every other condition "
          "(e.g. Very_High here and Medium or lower in all the others); these are where the conditions differ.")
print(f"\nThe background is {bg}. Sets of fewer than 10 genes are not tested, and a term counts as significant with an adjusted "
      "p-value below 0.05 and 3 or more genes of the set. The sets come from no statistical test between conditions, so these "
      "results describe the transcriptional profile of each condition, not differences shown to be significant.")

summary = list(csv.DictReader(open(os.path.join(d, "expression_level_summary.tsv"), encoding="utf-8"), delimiter="\t"))
sig = list(csv.DictReader(open(os.path.join(d, "expression_level_enrichment_significant.tsv"), encoding="utf-8"), delimiter="\t"))
sets = list(dict.fromkeys(r["Set"] for r in summary))


def p_adj(r):
    try:
        return float(r["p.adjust"])
    except (KeyError, ValueError):
        return 1.0


for cond in conds:
    rows = [r for r in summary if r["Condition"] == cond]
    print("\n.. container:: rgse-fold rgse-fold-closed\n")
    print(f"   **{esc(cond)}**: significant terms per set and database, and the three with the lowest adjusted p-value over all databases.\n")
    print("   .. list-table::")
    print("      :header-rows: 1\n")
    print("      * - Set\n        - Genes")
    for db in dbs:
        print("        - " + db_label.get(db, db))
    print("        - Top terms")
    for s in sets:
        sub = {r["Database"]: r for r in rows if r["Set"] == s}
        if not sub:
            continue
        genes = next(iter(sub.values()))["Genes"]
        tested = any(r["Status"] == "ok" for r in sub.values())
        top = sorted((r for r in sig if r["Condition"] == cond and r["Set"] == s), key=p_adj)[:3]
        top_txt = "; ".join(f"{esc(r['Description'])} ({db_label.get(r['Database'], r['Database'])}, {p_adj(r):.1e})" for r in top)
        print("      * - " + esc(s))
        print("        - " + genes)
        for db in dbs:
            print("        - " + (sub[db]["Terms_significant"] if db in sub and sub[db]["Status"] == "ok" else "\\-"))
        print("        - " + (top_txt or ("none" if tested else "not tested")))

figs = [s for s in sets if os.path.isfile(os.path.join(d, f"dotplot_{s}_GO_BP.png"))]
if figs:
    print("\n.. container:: rgse-fold rgse-fold-closed\n")
    print("   **Dot plots of GO biological processes**: the 10 terms with the lowest adjusted p-value in each condition, with the conditions side by side.\n")
    for s in figs:
        print(f"   .. figure:: ../{final_dir}/expression_level_enrichment/dotplot_{s}_GO_BP.png\n      :width: 700px\n\n      {esc(s)}\n")

links = [f"`{esc(s)} <expression_level_enrichment/dotplots_{s}.pdf>`__" for s in sets if os.path.isfile(os.path.join(d, f"dotplots_{s}.pdf"))]
print("\nFull tables: `expression_level_sets.tsv <expression_level_enrichment/expression_level_sets.tsv>`__ (mean log2(TPM + 1), level and "
      "_only flag of every gene in each condition), `expression_level_summary.tsv <expression_level_enrichment/expression_level_summary.tsv>`__, "
      "`expression_level_enrichment_significant.tsv <expression_level_enrichment/expression_level_enrichment_significant.tsv>`__ (every significant term)."
      + (" Dot plots of every database: " + ", ".join(links) + "." if links else "")
      + " Every term tested is in the ``expression_level_enrichment/tables`` folder of the results.")
if info.get("failed_sets", "0") not in ("", "0"):
    print(f"\n.. warning::\n\n   {info['failed_sets']} gene set(s) failed; see expression_level_enrichment/expression_level_enrichment.log.")
print("\n.. index:: Expression level enrichment")
ELPY
)


######### Transcription factor activity section (R_tf_activity.R wrote DGE/tf_activity/ when -tf_activity ran). Stays empty otherwise.
tf_section_rst=$(python3 - "$path/$final_dir_name/DGE/tf_activity" "$final_dir_name" <<'TFPY'
import csv, os, re, sys

d, final_dir = sys.argv[1], sys.argv[2]
info_file = os.path.join(d, "tf_activity_info.txt")
if not os.path.isfile(info_file):
    sys.exit(0)
info = dict(l.rstrip("\n").split("=", 1) for l in open(info_file, encoding="utf-8", errors="replace") if "=" in l)


def esc(s):
    s = str(s).replace("\\", "\\\\")
    for c in "*`|":
        s = s.replace(c, "\\" + c)
    return re.sub(r"_(?=\s|$|[,.;:)\]])", r"\\_", s)


def num(x, default=1.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


print("\n\nTranscription factor activity\n" + "-" * 84)
if info.get("status") != "done":
    print("\nThe transcription factor activity was requested but not inferred: "
          + esc(info.get("message", "see DGE/tf_activity/tf_activity.log.")))
    print("\n.. index:: TF activity")
    sys.exit(0)

orth = (" The genes were mapped to their human orthologs (``orthologs_human/gene_to_human.tsv``) and scored with the human regulons."
        if info.get("mapping") == "human_orthologs" else "")
print(f"The activity of each transcription factor (TF) is inferred from the expression changes of its targets in CollecTRI "
      f"({info.get('network_interactions', '?')} signed TF-target interactions of {info.get('network_tfs', '?')} TFs, {esc(info.get('network_organism', ''))}, "
      f"retrieved from OmniPath on {info.get('network_date', '?')}), with the univariate linear model of decoupleR. "
      f"{info.get('genes_in_network', '?')} of the {info.get('genes', '?')} genes of the comparisons are targets in it.{orth}")
print("\nThe gene statistic is the sign of the log2FC times the normal quantile of its p-value (the log2FC for a comparison without a test). "
      "A positive score means that the targets change as the TF's regulation predicts for a TF more active in the first condition of the comparison "
      "(the positive log2FC side), and a negative score, less active. "
      f"TFs with fewer than {info.get('minsize', '5')} measured targets are not tested; the p-values are adjusted within each comparison. "
      "The score reflects the targets, not the expression of the TF itself, and it rests on the regulons curated mostly from human and mouse studies.")

summary = list(csv.DictReader(open(os.path.join(d, "tf_activity_summary.tsv"), encoding="utf-8"), delimiter="\t"))
print("\n.. list-table::\n   :header-rows: 1\n")
print("   * - Comparison\n     - Genes scored\n     - TFs tested\n     - Higher (FDR < 0.05)\n     - Lower (FDR < 0.05)")
for r in summary:
    ok = r["Status"] == "ok"
    print(f"   * - {esc(r['Comparison'])}: {esc(r['Label'] or '')}")
    print(f"     - {r['Genes'] if ok else esc(r['Status'])}")
    for k in ("TFs_tested", "TFs_higher", "TFs_lower"):
        print(f"     - {r[k] if ok else chr(92) + '-'}")

if os.path.isfile(os.path.join(d, "tf_activity_heatmap.png")):
    print(f"\n.. figure:: ../{final_dir}/DGE/tf_activity/tf_activity_heatmap.png\n   :width: 700px\n\n"
          "   Scores of the TFs with FDR < 0.05 in any comparison (red: more active in the first condition; * FDR < 0.05).")

for r in summary:
    comp = r["Comparison"]
    f = os.path.join(d, f"tf_activity_{comp}.tsv")
    if r["Status"] != "ok" or not os.path.isfile(f):
        continue
    rows = list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
    print("\n.. container:: rgse-fold rgse-fold-closed\n")
    print(f"   **{esc(comp)}: {esc(r['Label'] or '')}**: the 10 TFs with the lowest FDR in each direction ({esc(r['Statistic'])}).\n")
    if os.path.isfile(os.path.join(d, f"tf_activity_{comp}.png")):
        print(f"   .. figure:: ../{final_dir}/DGE/tf_activity/tf_activity_{comp}.png\n      :width: 650px\n")
    for direction, word in (("higher", "More active"), ("lower", "Less active")):
        sel = sorted((x for x in rows if x["direction"] == direction), key=lambda x: (num(x["FDR"]), -abs(num(x["score"], 0))))[:10]
        if not sel:
            continue
        print(f"   {word} in the first condition:\n")
        print("   .. list-table::\n      :header-rows: 1\n")
        print("      * - TF\n        - Score\n        - FDR\n        - Targets\n        - Top targets (log2FC)")
        for x in sel:
            print(f"      * - {esc(x['TF'])}\n        - {num(x['score'], 0):.2f}\n        - {num(x['FDR']):.2g}\n        - {x['targets_measured']}\n        - {esc(x['top_targets']) or chr(92) + '-'}")
        print()
    print(f"   Every TF tested: `tf_activity_{comp}.tsv <DGE/tf_activity/tf_activity_{comp}.tsv>`__.")

print("\nFull tables: `tf_activity_summary.tsv <DGE/tf_activity/tf_activity_summary.tsv>`__, `tf_activity_all.tsv <DGE/tf_activity/tf_activity_all.tsv>`__ "
      "(every TF of every comparison), `tf_activity_score_matrix.tsv <DGE/tf_activity/tf_activity_score_matrix.tsv>`__; "
      "bar plots of every comparison: `tf_activity_barplots.pdf <DGE/tf_activity/tf_activity_barplots.pdf>`__.")
print("\n.. index:: TF activity")
TFPY
)


######### Venn diagrams section (R_process_reanalyzer_GSE.R tarred them into DGE/venn_diagrams.tar).
######### Images are shown only when there are few; the archive is always linked.
venn_section_rst=""
venn_tar="$path/$final_dir_name/DGE/venn_diagrams.tar"
if [ -s "$venn_tar" ] && tar tf "$venn_tar" 2>/dev/null | grep -q '^Venn_diagram'; then
	rm -rf venn; mkdir -p venn
	venn_n=$(tar tf "$venn_tar" | grep -c '^Venn_diagram_combn_[0-9]*\.png$')
	if [ "$venn_n" -le 6 ]; then
		tar xf "$venn_tar" -C venn 2>/dev/null
	else
		tar xf "$venn_tar" -C venn --wildcards 'Venn_diagram_complete*' 2>/dev/null
	fi
	venn_section_rst=$(python3 - "$path/$final_dir_name/DGE" "$final_dir_name" "$venn_n" <<'VENNPY'
import glob, os, re, sys

dge, final_dir, n_png = sys.argv[1], sys.argv[2], int(sys.argv[3])
labels = {}
for f in glob.glob(os.path.join(dge, "DGE_analysis_comp*.txt")):
    m = re.fullmatch(r"DGE_analysis_(comp\d+)\.txt", os.path.basename(f))
    if not m:
        continue
    with open(f, encoding="utf-8", errors="replace") as fh:
        header = [c.strip('"') for c in fh.readline().rstrip("\n").split("\t")]
    lfc = next((c for c in header if c.startswith("logFC")), "")
    if lfc:
        labels[m.group(1)] = " vs ".join(p[2:] if p.startswith("__") else p for p in lfc[len("logFC"):].split("__VS__"))
combn = {}
lc = os.path.join(dge, "list_combn.txt")
if os.path.isfile(lc):
    for line in open(lc, encoding="utf-8", errors="replace"):
        m = re.match(r"Comparison number (\d+): (.*)", line.strip())
        if m:
            combn[int(m.group(1))] = [s.strip() for s in m.group(2).split("//")]

print("\n\nVenn diagrams\n" + "-" * 84)
print("Overlap of the differentially expressed genes (FDR < 0.05) between comparisons. The diagrams name each "
      "comparison by its number:\n")
for c in sorted(labels, key=lambda k: int(k[4:])):
    print(f"* {c}: {labels[c]}")
if os.path.isfile("venn/Venn_diagram_complete.svg"):
    print("\n.. figure:: venn/Venn_diagram_complete.svg\n   :width: 640px\n")
    txt = " The genes in each region are listed in :download:`Venn_diagram_complete.txt <venn/Venn_diagram_complete.txt>`." \
        if os.path.isfile("venn/Venn_diagram_complete.txt") else ""
    print(f"   All comparisons together (nVennR).{txt}")
else:
    print("\nThe diagram of all comparisons together is only drawn for up to 7 comparisons.")
if n_png and n_png <= 6:
    for i in range(1, n_png + 1):
        if not os.path.isfile(f"venn/Venn_diagram_combn_{i}.png"):
            continue
        sets = ", ".join(combn.get(i, [])) or f"diagram {i}"
        print(f"\n.. figure:: venn/Venn_diagram_combn_{i}.png\n   :width: 380px\n\n   {sets}")
elif n_png:
    print(f"\nThere are {n_png} diagrams of four comparisons each (every combination of four), too many to show "
          f"here; they are in the archive below, and :download:`list_combn.txt <../{final_dir}/DGE/list_combn.txt>` "
          f"gives the comparisons in each one.")
print("\n.. raw:: html\n\n   <a href=\"venn_diagrams.tar\" download>Download all Venn diagrams (tar archive)</a><br>")
print("\n.. index:: Venn")
VENNPY
)
fi

provenance_rst=""
if [ -d "$path/provenance" ]; then
	provenance_rst="
Provenance
------------------------------------------------------------------------------------
How this report was produced: pipeline version and commit, container and host, tool and package versions, and checksums of the reference files. The options in effect at each invocation of the pipeline are kept as YAML files that can be given back to '-options' to repeat the analysis.
"
	[ -n "$options_file" ] && [ -s "$path/$(basename "$options_file")" ] && provenance_rst="$provenance_rst
Input YAML configuration used for this run: :download:\`$(basename "$options_file") <../$(basename "$options_file")>\`
"
	[ -s "$path/provenance/run_parameters_latest.yaml" ] && provenance_rst="$provenance_rst
Options of the latest invocation: :download:\`run_parameters_latest.yaml <../provenance/run_parameters_latest.yaml>\`
"
	[ -s "$path/provenance/run_history.tsv" ] && provenance_rst="$provenance_rst
.. literalinclude:: ../provenance/run_history.tsv
   :caption: Invocations of the pipeline on this folder (a resumed run starts at From_step)
"
	[ -s "$path/provenance/tool_versions.txt" ] && provenance_rst="$provenance_rst
.. literalinclude:: ../provenance/tool_versions.txt
   :caption: Pipeline and tool versions
"
	[ -s "$path/provenance/R_packages.txt" ] && provenance_rst="$provenance_rst
.. literalinclude:: ../provenance/R_packages.txt
   :caption: R and main R packages
"
	[ -s "$path/provenance/reference_checksums.tsv" ] && provenance_rst="$provenance_rst
.. literalinclude:: ../provenance/reference_checksums.tsv
   :caption: Reference files (MD5, size in bytes, path)
"
	[ -s "$path/provenance/python_packages.txt" ] && provenance_rst="$provenance_rst
All Python packages: :download:\`python_packages.txt <../provenance/python_packages.txt>\`
"
	provenance_rst="$provenance_rst
.. index:: Provenance
"
fi

volcano_section_rst=""
if compgen -G "$path/$final_dir_name/DGE/Volcano_plot_*.pdf" > /dev/null; then
	volcano_section_rst="


Volcano plots
------------------------------------------------------------------------------------

.. include_matching_files:: Volcano_plot_*.pdf ../$final_dir_name/DGE/

.. index:: Volcano"
fi

######### Modify index.rst
echo "
Welcome to $project_name report!
####################################################################################


Summary of samples and experimental conditions
------------------------------------------------------------------------------------
.. literalinclude:: ../reads_study_info/samples_info.txt
.. literalinclude:: ../reads_study_info/organism.txt
.. literalinclude:: ../$final_dir_name/QC_and_others/reads_numbers.txt
.. literalinclude:: ../miARma_out0/Pre_fastqc_results/list_of_files.txt
.. index:: Samples



Summary of comparisons and covariables
------------------------------------------------------------------------------------
.. include_matching_files:: design_possible_*.txt ../reads_study_info/

Covariables or potential batch effect:

$batch_vec_inc
$batch_bio_inc
$covar_inc
$ai_design_rst
.. index:: Comparisons



Layout and strandedness
------------------------------------------------------------------------------------
$layout_inc
$strand_inc
.. index:: Layout



$(if [ -d "$path/preliminar_rrna_qc" ] && [ -f "$path/preliminar_rrna_qc/rRNA_mapping_summary_R1.tsv" ]; then echo "
Preliminary rRNA QC
------------------------------------------------------------------------------------
rRNA contamination was assessed by mapping R1 reads against rRNA reference databases using Bowtie2.

.. raw:: html

   <a href=\"rRNA_mapping_barplot.html\" target=\"_blank\">Click to open interactive rRNA mapping barplot</a><br>

.. literalinclude:: ../preliminar_rrna_qc/rRNA_mapping_summary_R1.tsv

.. index:: rRNA QC
"; fi)
$align_section_rst



QC analyses
------------------------------------------------------------------------------------
Please use the following links:

.. raw:: html
   
   <a href=\"multiqc_report.html\" target=\"_blank\">Click to open report by MultiQC</a><br>
${rnaseqqc_links}${bamqc_links}${multibamqc_group_links}$(if [ -f "$path/miARma_out0/star_results/multibamqc_results/multisampleBamQcReport.html" ] || [ -f "$path/$final_dir_name/multisampleBamQcReport.html" ] || [ $(find "$path/miARma_out0" -name "multisampleBamQcReport.html" 2>/dev/null | wc -l) -gt 0 ]; then echo "   <a href=\"multisampleBamQcReport.html\" target=\"_blank\">Click to open Multi-sample BAM QC by Qualimap</a><br>"; fi)$(if [ -f "$path/$final_dir_name/QC_and_others/${project_name}_norm_QC_commented.pdf" ]; then echo "   <a href=\"${project_name}_norm_QC_commented.pdf\" target=\"_blank\">Click to open PDF with multiple QC figures (with AI commentary)</a><br>"; else echo "   <a href=\"${project_name}_norm_QC.pdf\" target=\"_blank\">Click to open PDF with multiple QC figures</a>$(if [ -f "$path/$final_dir_name/QC_and_others/QC_AI_commentary_slides.pdf" ]; then echo " - <a href=\"QC_AI_commentary_slides.pdf\" target=\"_blank\">AI commentary slides</a>"; fi)<br>"; fi)
$(if [ -f "$path/$final_dir_name/QC_and_others/${project_name}_adjusted_QC_commented.pdf" ]; then echo "   <a href=\"${project_name}_adjusted_QC_commented.pdf\" target=\"_blank\">Click to open PDF with multiple QC figures if batch correction/adjusted counts (with AI commentary)</a><br>"; elif [ -f "$path/$final_dir_name/QC_and_others/${project_name}_adjusted_QC.pdf" ]; then echo "   <a href=\"${project_name}_adjusted_QC.pdf\" target=\"_blank\">Click to open PDF with multiple QC figures if batch correction/adjusted counts</a><br>"; fi)

.. index:: QC analyses



$outlier_section_rst



Counts
------------------------------------------------------------------------------------
Please use the following links:

.. raw:: html
   
   <a href=\"TPM_counts_genes_log2_1_categ.txt\" target=\"_blank\">Click to get TPM counts (log2 + 1)</a>$(if [ -f "$path/$final_dir_name/TPM_counts_genes_log2_1_categ.xlsx" ]; then echo ' (<a href="TPM_counts_genes_log2_1_categ.xlsx" target="_blank">xlsx version</a>)'; fi)<br>
   <a href=\"RPKM_counts_genes_log2_1_categ.txt\" target=\"_blank\">Click to get RPKM counts (log2 + 1)</a>$(if [ -f "$path/$final_dir_name/RPKM_counts_genes_log2_1_categ.xlsx" ]; then echo ' (<a href="RPKM_counts_genes_log2_1_categ.xlsx" target="_blank">xlsx version</a>)'; fi)<br>
   <a href=\"CPM_counts_genes_log2_1_categ.txt\" target=\"_blank\">Click to get CPM counts (log2 + 1)</a>$(if [ -f "$path/$final_dir_name/CPM_counts_genes_log2_1_categ.xlsx" ]; then echo ' (<a href="CPM_counts_genes_log2_1_categ.xlsx" target="_blank">xlsx version</a>)'; fi)

If requested, please go to \"$project_name/$final_dir_name/violin\" to check out the figures showing the transcriptional profiles of genes of interest. You may also find the tables \"_annotation.txt\" including the gene annotation available.$(if [ -n "$explorede_files" ]; then echo " The exploreDE app may also be used (see below)."; fi)
$ai_counts_rst
.. index:: Counts



Housekeeping genes
------------------------------------------------------------------------------------
.. include_matching_files:: HK_genes_*_10.txt ../$final_dir_name/DGE

.. index:: Housekeeping genes



Differentially Expressed Genes
------------------------------------------------------------------------------------
List of comparisons: 
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. include_matching_files:: list_comp.txt ../$final_dir_name/DGE/
$(if [ -f "$path/$final_dir_name/DGE/de_methods.txt" ]; then echo "
Test, gene filter and samples per condition of each comparison. BCV is edgeR's biological coefficient of variation: the common value estimated from the replicates in the model (with DESeq2, limma or the Wilcoxon test, still edgeR's estimate from the same counts), or the fixed value given with -bcv/-fixed_bcv when a condition has a single sample:

.. literalinclude:: ../$final_dir_name/DGE/de_methods.txt
"; fi)

DEGs:
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. include_matching_files:: DGE_analysis_comp*.txt ../$final_dir_name/DGE/ degs
.. index:: DEGs
$volcano_section_rst
$venn_section_rst
$leave_out_section_rst



Functional enrichment analyses
------------------------------------------------------------------------------------
Please use the following links:

$(if [ -f "$path/$final_dir_name/DGE/functional_enrichment_report.html" ] || [ -f "$path/$final_dir_name/DGE/functional_enrichment_report_minimal.html" ]; then echo "
.. raw:: html
"; fi)
$(if [ -f "$path/$final_dir_name/DGE/functional_enrichment_report.html" ]; then echo "
   <a href=\"functional_enrichment_report.html\" target=\"_blank\">Click to open Functional Enrichment HTML Report</a><br>"; fi)
$(if [ -f "$path/$final_dir_name/DGE/functional_enrichment_report_minimal.html" ]; then echo "
   <a href=\"functional_enrichment_report_minimal.html\" target=\"_blank\">Click to open minimal Functional Enrichment HTML Report (tables only, no plots)</a><br>"; fi)

$(if [ -f "$path/$final_dir_name/DGE/funct_enrichment_analyses.tar.gz" ]; then echo "You can also download all raw enrichment result files: :download:\`tar.gz archive <../$final_dir_name/DGE/funct_enrichment_analyses.tar.gz>\`"; fi)
$(if [ ! -f "$path/$final_dir_name/DGE/functional_enrichment_report.html" ] && [ ! -f "$path/$final_dir_name/DGE/functional_enrichment_report_minimal.html" ] && [ ! -f "$path/$final_dir_name/DGE/funct_enrichment_analyses.tar.gz" ]; then echo "Functional enrichment not requested or not available"; fi)
$(capping_notes_rst "$path/$final_dir_name/DGE/analysis_capping_notes.txt")

.. index:: Funct_enrich
$exprlevel_section_rst
$lit_section_rst
$enc_section_rst
$tf_section_rst



$(if [ -n "$explorede_files" ]; then echo "
Interactive exploration (exploreDE)
------------------------------------------------------------------------------------
The counts, the differential expression results and the clusterProfiler GO over-representation and GSEA results of this analysis are saved in $(if [ $(echo "$explorede_files" | wc -l) -gt 1 ]; then echo "one exploreDE file per design, since the comparisons come from more than one design and each file groups the samples by the design of its comparisons"; else echo "one exploreDE file"; fi), to browse them interactively and make figures in the \`exploreDE <https://github.com/fgcz/exploreDE>\`_ Shiny app (also in the \`\`exploreDE\`\` folder of the results):
$explorede_links

Each file holds only the genes that passed the expression filter, which are the ones tested for differential expression, and only the GO terms with an adjusted p-value of 0.05 or lower, so the app lists fewer genes and terms than the full tables.

To open a file, either:

1. Upload it on the landing page of FGCZ's exploreDE instance (up to 1 GB; the file is kept in memory for your session only):

   .. raw:: html

      <a href=\"https://shiny-public.fgcz.uzh.ch/app/exploreDE\" target=\"_blank\">Open the exploreDE Shiny app</a>

2. Run the app from the reanalyzerGSE image, which includes exploreDE, in the folder holding the file, and then open http://localhost:8765 in a browser. From a laptop, forward the port first with \`\`ssh -L 8765:127.0.0.1:8765 <server>\`\`.

   .. code-block:: bash

      apptainer exec reanalyzerGSE.sif Rscript -e 'library(exploreDE); exploreDE(\"$explorede_first\", host = \"127.0.0.1\", port = 8765, launch.browser = FALSE)'

3. Install exploreDE in R with \`\`BiocManager::install(\"fgcz/exploreDE\")\`\` and run \`\`library(exploreDE); exploreDE(\"$explorede_first\")\`\`.
$(if [ -d "$path/$final_dir_name/DGE/clusterProfiler_objects" ]; then echo "
The clusterProfiler objects behind these results are in the \`\`DGE/clusterProfiler_objects\`\` folder, one \`\`.qs2\`\` file per comparison, to be read in R with \`\`qs2::qs_read()\`\`."; fi)

.. index:: exploreDE
"; fi)



Genome browser visualization (IGV)
------------------------------------------------------------------------------------
Alignment files (.bam) and coverage tracks (.bw) generated by reanalyzerGSE can be visualized using a genome browser, for example the Integrative Genomics Viewer (IGV). You can use the desktop application or the online version:

.. raw:: html

   <a href=\"https://igv.org/app/\" target=\"_blank\">Open IGV online (igv.org/app)</a><br>
   <a href=\"https://igv.org/doc/desktop/\" target=\"_blank\">Download IGV desktop</a>

A local R Shiny app (``igvShinyApp.R``) has also been placed in your results folder, with the paths to the reference genome, annotation and BigWig coverage tracks pre-filled from the pipeline. The paths are written relative to the app's folder, so the app also works outside the container as long as the results and the input files keep their relative locations. Launch it from an R console started in the folder that contains the results folder:

.. code-block:: r

   shiny::runApp(\"$final_dir_name/igvShinyApp.R\")

.. index:: IGV



$(if [ -f "$path/step_times.tsv" ]; then echo "
Pipeline timing
------------------------------------------------------------------------------------
Wall-clock time per pipeline step:

.. code-block:: text

$timing_block
$(if [ -f "$path/$final_dir_name/QC_and_others/pipeline_gantt_chart.pdf" ]; then echo "
A Gantt chart of the same timeline is also available:

.. raw:: html

   <a href=\"pipeline_gantt_chart.pdf\" target=\"_blank\">Click to open Pipeline Gantt Chart (PDF)</a><br>
"; fi)

.. index:: Pipeline timing
"; fi)
$provenance_rst
" > index.rst

######### Build
sphinx-build -M html . . &>> sphinx.log
rm -rf aligner_qc venn

######### Compress the report:
# tar cf - $path/sphinx_report/ | pigz --best > $path/sphinx_report.tar.gz && rm -rf $path/sphinx_report/

# Make a report in the main folder, correcting the paths:
if [ -f "$path/sphinx_report/html/index.html" ]; then
	cp $path/sphinx_report/html/index.html $path/final_report.html
	sed -i 's,href="_static/,href="sphinx_report/html/_static/,g' $path/final_report.html
	sed -i 's,href="_source,href="sphinx_report/html/_source,g' $path/final_report.html
	sed -i 's,href="_downloads,href="sphinx_report/html/_downloads,g' $path/final_report.html
	sed -i 's,href="genindex,href="sphinx_report/html/genindex,g' $path/final_report.html
	sed -i 's,href="search,href="sphinx_report/html/search,g' $path/final_report.html
	sed -i "s,href=\"$project_name,href=\"sphinx_report/html/$project_name,g" $path/final_report.html
	sed -i 's,href="multi,href="sphinx_report/html/multi,g' $path/final_report.html
	sed -i 's,href="Volcano,href="sphinx_report/html/Volcano,g' $path/final_report.html
	sed -i 's,href="TPM,href="sphinx_report/html/TPM,g' $path/final_report.html
	sed -i 's,href="RPKM,href="sphinx_report/html/RPKM,g' $path/final_report.html
	sed -i 's,href="CPM,href="sphinx_report/html/CPM,g' $path/final_report.html
	sed -i 's,href="DGE_analysis_comp,href="sphinx_report/html/DGE_analysis_comp,g' $path/final_report.html
	sed -i 's,href="functional_enrichment_report,href="sphinx_report/html/functional_enrichment_report,g' $path/final_report.html
	sed -i 's,href="sample_outliers/,href="sphinx_report/html/sample_outliers/,g' $path/final_report.html
	sed -i 's,href="venn_diagrams,href="sphinx_report/html/venn_diagrams,g' $path/final_report.html
	sed -i 's,href="leave_out/,href="sphinx_report/html/leave_out/,g' $path/final_report.html
	sed -i 's,href="rnaseqqc_results/,href="sphinx_report/html/rnaseqqc_results/,g' $path/final_report.html
	sed -i 's,href="bamqc_results/,href="sphinx_report/html/bamqc_results/,g' $path/final_report.html
	sed -i 's,href="QC_AI_commentary_slides,href="sphinx_report/html/QC_AI_commentary_slides,g' $path/final_report.html
	sed -i 's,href="rRNA_mapping_barplot,href="sphinx_report/html/rRNA_mapping_barplot,g' $path/final_report.html
	sed -i 's,href="pipeline_gantt_chart,href="sphinx_report/html/pipeline_gantt_chart,g' $path/final_report.html
	sed -i 's,src="_static/,src="sphinx_report/html/_static/,g' $path/final_report.html
	sed -i 's,src="_images/,src="sphinx_report/html/_images/,g' $path/final_report.html
else
	echo "WARNING: Sphinx build did not produce index.html. Check sphinx_report/sphinx.log for details."
fi

echo -e "\n\nfinal_report.html contains the report with the main results generated by Sphinx!\n\n"

#!/usr/bin/env python3
"""Display and save a formatted alignment summary table for STAR, HISAT2, or Kallisto.

Parses aligner logs and displays:
  - Sample Name
  - Total Input Reads
  - Uniquely Mapped Reads & Percentage
  - Multi-Mapped Reads & Percentage
  - Overall Alignment Rate (with ANSI color coding)
  - Reads in the BAM file as a percentage of the reads in the FASTQ file, checked against
    what is expected (100% when the BAM keeps the unaligned reads, the alignment rate when not)
"""

import argparse
import glob
import json
import os
import re
import sys
import zipfile

BAM_TOLERANCE_PCT = 1.0


def format_number(num):
    """Format numbers cleanly (e.g. 1.25 M, 450.2 K, or exact count)."""
    if num >= 1e6:
        return f"{num / 1e6:.2f} M"
    elif num >= 1e3:
        return f"{num / 1e3:.1f} K"
    else:
        return f"{int(num)}"


def flagstat_reads(path):
    """Reads in a BAM from its samtools flagstat (primary records, halved for paired-end data),
    and whether the BAM keeps unaligned reads. None when the file cannot be read."""
    counts = {}
    try:
        with open(path, "r", errors="ignore") as f:
            for line in f:
                m = re.match(r"\s*(\d+) \+ (\d+) (.+?)\s*(?:\(.*)?$", line)
                if m:
                    counts.setdefault(m.group(3).strip(), int(m.group(1)) + int(m.group(2)))
    except OSError:
        return None
    total = counts.get("in total")
    if total is None:
        return None
    primary = counts.get("primary", total - counts.get("secondary", 0) - counts.get("supplementary", 0))
    if counts.get("paired in sequencing", 0) > 0:
        primary = primary // 2
    return primary, total - counts.get("mapped", total) > 0


def fastqc_reads(path):
    """Total Sequences of a FastQC zip, or None when it cannot be read."""
    try:
        with zipfile.ZipFile(path) as z:
            name = next(n for n in z.namelist() if n.endswith("/fastqc_data.txt"))
            for line in z.read(name).decode("utf-8", errors="ignore").splitlines():
                if line.startswith("Total Sequences\t"):
                    return int(line.split("\t")[1])
    except (OSError, zipfile.BadZipFile, StopIteration, ValueError, IndexError):
        return None
    return None


def add_bam_check(s, tag):
    """Compare the reads in the sample's BAM with the reads in its R1 FASTQ (counted by FastQC)."""
    s.update(fastq=None, bam=None, bam_fastq_pct=None, bam_expected_pct=None, bam_check="")
    res_dir = s.get("res_dir")
    if not res_dir:
        return
    fqc_dir = os.path.join(os.path.dirname(res_dir), "Pre_fastqc_results")
    if not os.path.isdir(os.path.join(fqc_dir, "_skip_")):
        for suffix in ("_1_fastqc.zip", "_R1_fastqc.zip"):
            path = os.path.join(fqc_dir, s["sample"] + suffix)
            if os.path.isfile(path):
                s["fastq"] = fastqc_reads(path)
                break
    bam = None
    prefix = s.get("prefix", s["sample"])
    for path in (os.path.join(res_dir, "samtools_results", f"{prefix}_{tag}.bam_flagstat.txt"),
                 os.path.join(res_dir, f"{prefix}_{tag}.bam.flagstat")):
        if os.path.isfile(path):
            bam = flagstat_reads(path)
            break
    if bam is None:
        return
    s["bam"], keeps_unaligned = bam
    if not s["fastq"]:
        return
    s["bam_fastq_pct"] = s["bam"] * 100.0 / s["fastq"]
    if keeps_unaligned:
        s["bam_expected_pct"] = 100.0
    elif tag == "STAR" and s["total"] > 0:
        s["bam_expected_pct"] = (s["unique"] + s["multi"]) * 100.0 / s["total"]
    else:
        s["bam_check"] = "not checked"
        return
    diff = s["bam_fastq_pct"] - s["bam_expected_pct"]
    s["bam_check"] = "ok" if abs(diff) <= BAM_TOLERANCE_PCT else ("fewer reads than expected" if diff < 0 else "more reads than expected")


def parse_alignment_stats(analysis_dir, aligner=""):
    """Parse log files from STAR, HISAT2, or Kallisto and return structured stats."""
    sample_stats = {}  # sample_name -> dict

    # 1. Search for HISAT2 logs
    hisat2_logs = glob.glob(f"{analysis_dir}/**/hisat2_results/*_hisat2.log", recursive=True)
    if not hisat2_logs:
        hisat2_logs = [f for f in glob.glob(f"{analysis_dir}/**/*_hisat2.log", recursive=True) if "sphinx" not in f]

    # 2. Search for STAR logs
    star_logs = glob.glob(f"{analysis_dir}/**/star_results/*Log.final.out", recursive=True)
    if not star_logs:
        star_logs = [f for f in glob.glob(f"{analysis_dir}/**/*Log.final.out", recursive=True) if "sphinx" not in f]

    # 3. Search for Kallisto logs
    kallisto_logs = glob.glob(f"{analysis_dir}/**/kallisto_results/*/run_info.json", recursive=True)
    if not kallisto_logs:
        kallisto_logs = [f for f in glob.glob(f"{analysis_dir}/**/run_info.json", recursive=True) if "sphinx" not in f]

    # 4. Search for bowtie1 logs (small RNA mode)
    bowtie1_logs = glob.glob(f"{analysis_dir}/**/bowtie1_results/*_bowtie1.log", recursive=True)

    detected_aligner = aligner.upper() if aligner else "ALIGNMENT"

    if hisat2_logs and (not aligner or aligner.lower() == "hisat2"):
        detected_aligner = "HISAT2"
        for log_path in hisat2_logs:
            sample = os.path.basename(log_path).replace("_hisat2.log", "").replace(".log", "")
            if sample in sample_stats:
                continue

            total_reads = 0
            unique_reads = 0
            unique_pct = 0.0
            multi_reads = 0
            multi_pct = 0.0
            overall_rate = 0.0

            with open(log_path, "r", errors="ignore") as f:
                content = f.read()

            # Total pairs / reads
            m = re.search(r'Total (?:pairs|reads):\s*(\d+)', content)
            if m:
                total_reads = int(m.group(1))

            # Overall alignment rate
            m = re.search(r'Overall alignment rate:\s*([\d\.]+)%', content)
            if not m:
                m = re.search(r'([\d\.]+)%\s*overall alignment rate', content)
            if m:
                overall_rate = float(m.group(1))

            # Unique alignment
            m = re.search(r'Aligned (?:concordantly )?1 time:\s*(\d+)\s*\(([\d\.]+)%\)', content)
            if m:
                unique_reads = int(m.group(1))
                unique_pct = float(m.group(2))

            # Multi-mapping
            m = re.search(r'Aligned (?:concordantly )?>1 times:\s*(\d+)\s*\(([\d\.]+)%\)', content)
            if m:
                multi_reads = int(m.group(1))
                multi_pct = float(m.group(2))

            # Legacy HISAT2 summary format fallback
            if total_reads == 0:
                m = re.search(r'(\d+)\s*reads; of these:', content)
                if m:
                    total_reads = int(m.group(1))
                m = re.search(r'(\d+)\s*\(([\d\.]+)%\)\s*aligned exactly 1 time', content)
                if m:
                    unique_reads = int(m.group(1))
                    unique_pct = float(m.group(2))
                m = re.search(r'(\d+)\s*\(([\d\.]+)%\)\s*aligned >1 times', content)
                if m:
                    multi_reads = int(m.group(1))
                    multi_pct = float(m.group(2))

            sample_stats[sample] = {
                "sample": sample,
                "total": total_reads,
                "unique": unique_reads,
                "unique_pct": unique_pct,
                "multi": multi_reads,
                "multi_pct": multi_pct,
                "overall_pct": overall_rate,
                "res_dir": os.path.dirname(log_path),
            }

    elif star_logs and (not aligner or aligner.lower() == "star"):
        detected_aligner = "STAR"
        for log_path in star_logs:
            prefix = os.path.basename(log_path).replace("_STAR_Log.final.out", "").replace("_Log.final.out", "").replace("Log.final.out", "")
            sample = re.sub(r"_R?1\.(fastq|fq)(\.gz)?$", "", prefix) or prefix
            if sample in sample_stats:
                continue

            total_reads = 0
            unique_reads = 0
            unique_pct = 0.0
            multi_reads = 0
            multi_pct = 0.0

            def star_field(line, cast):
                parts = line.split("|")
                if len(parts) < 2:
                    return None
                try:
                    return cast(parts[1].replace("%", "").strip())
                except ValueError:
                    return None

            with open(log_path, "r", errors="ignore") as f:
                for line in f:
                    if "Number of input reads" in line:
                        v = star_field(line, int); total_reads = total_reads if v is None else v
                    elif "Uniquely mapped reads number" in line:
                        v = star_field(line, int); unique_reads = unique_reads if v is None else v
                    elif "Uniquely mapped reads %" in line:
                        v = star_field(line, float); unique_pct = unique_pct if v is None else v
                    elif "Number of reads mapped to multiple loci" in line:
                        v = star_field(line, int); multi_reads = multi_reads if v is None else v
                    elif "% of reads mapped to multiple loci" in line:
                        v = star_field(line, float); multi_pct = multi_pct if v is None else v

            overall_rate = unique_pct + multi_pct
            sample_stats[sample] = {
                "sample": sample,
                "total": total_reads,
                "unique": unique_reads,
                "unique_pct": unique_pct,
                "multi": multi_reads,
                "multi_pct": multi_pct,
                "overall_pct": overall_rate,
                "res_dir": os.path.dirname(log_path),
                "prefix": prefix,
            }

    elif kallisto_logs and (not aligner or aligner.lower() == "kallisto"):
        detected_aligner = "Kallisto"
        for log_path in kallisto_logs:
            sample = os.path.basename(os.path.dirname(log_path))
            if sample in sample_stats:
                continue
            try:
                with open(log_path, "r") as f:
                    info = json.load(f)
                total_reads = int(info.get("n_processed", 0))
                unique_reads = int(info.get("n_unique", 0))
                unique_pct = float(info.get("p_unique", 0.0))
                pseudo_reads = int(info.get("n_pseudoaligned", 0))
                pseudo_pct = float(info.get("p_pseudoaligned", 0.0))
                multi_reads = max(0, pseudo_reads - unique_reads)
                multi_pct = max(0.0, pseudo_pct - unique_pct)

                sample_stats[sample] = {
                    "sample": sample,
                    "total": total_reads,
                    "unique": unique_reads,
                    "unique_pct": unique_pct,
                    "multi": multi_reads,
                    "multi_pct": multi_pct,
                    "overall_pct": pseudo_pct,
                }
            except Exception:
                pass

    elif bowtie1_logs and (not aligner or aligner.lower() == "bowtie1"):
        detected_aligner = "bowtie1"
        for log_path in bowtie1_logs:
            sample = os.path.basename(log_path).replace("_bowtie1.log", "")
            if sample in sample_stats:
                continue
            with open(log_path, "r", errors="ignore") as f:
                content = f.read()
            total_reads = aligned_reads = 0
            aligned_pct = 0.0
            m = re.search(r'# reads processed:\s*(\d+)', content)
            if m:
                total_reads = int(m.group(1))
            m = re.search(r'# reads with at least one (?:reported )?alignment:\s*(\d+)\s*\(([\d\.]+)%\)', content)
            if m:
                aligned_reads = int(m.group(1))
                aligned_pct = float(m.group(2))
            sample_stats[sample] = {
                "sample": sample,
                "total": total_reads,
                "unique": aligned_reads,
                "unique_pct": aligned_pct,
                "multi": 0,
                "multi_pct": 0.0,
                "overall_pct": aligned_pct,
                "res_dir": os.path.dirname(log_path),
            }

    stats = list(sample_stats.values())
    tag = {"HISAT2": "hisat2", "STAR": "STAR", "bowtie1": "bowtie1"}.get(detected_aligner)
    for s in stats:
        if tag:
            add_bam_check(s, tag)
        else:
            s.update(fastq=None, bam=None, bam_fastq_pct=None, bam_expected_pct=None, bam_check="")
    return detected_aligner, stats


def colorize(text, ansi_code, use_color=True):
    """Wrap text in ANSI color escape codes only if use_color is True."""
    if use_color:
        return f"\033[{ansi_code}m{text}\033[0m"
    return text


def display_and_save_stats(analysis_dir, aligner="", save_path=None, force_no_color=False):
    """Print a clean terminal table and optionally save to TSV."""
    detected_aligner, stats = parse_alignment_stats(analysis_dir, aligner)

    if not stats:
        print(f"\n[Alignment Summary] No alignment log files found in {analysis_dir}.")
        return

    # Check if stdout is an interactive terminal and no color-suppression is requested
    use_color = sys.stdout.isatty() and not force_no_color and "NO_COLOR" not in os.environ

    # Sort samples alphabetically
    stats = sorted(stats, key=lambda x: x["sample"])

    show_bam = any(s["bam_fastq_pct"] is not None for s in stats)
    width = 92 if show_bam else 80

    # Header
    print("\n" + "=" * width)
    print(f"  ALIGNMENT SUMMARY TABLE ({detected_aligner})")
    print("=" * width)
    print(f"{'Sample':<25} {'Total Reads':<14} {'Uniquely Mapped':<20} {'Multi-Mapped':<18} {'Overall Rate':<12}" + (" BAM/FASTQ" if show_bam else ""))
    print("-" * width)

    total_input = 0
    total_uniq = 0
    total_multi = 0

    for s in stats:
        s_name = s["sample"][:23]
        tot_str = format_number(s["total"])
        uniq_str = f"{format_number(s['unique'])} ({s['unique_pct']:.1f}%)"
        multi_str = f"{format_number(s['multi'])} ({s['multi_pct']:.1f}%)"

        rate = s["overall_pct"]
        rate_clean = f"{rate:6.2f}%"

        # Color coding: Green >= 70%, Yellow 40-70%, Red < 40%
        if rate >= 70.0:
            rate_fmt = colorize(rate_clean, "1;32", use_color)
        elif rate >= 40.0:
            rate_fmt = colorize(rate_clean, "1;33", use_color)
        else:
            rate_fmt = colorize(rate_clean, "1;31", use_color)

        bam_str = ""
        if show_bam:
            bam_str = "      -" if s["bam_fastq_pct"] is None else f"{s['bam_fastq_pct']:6.2f}%"
            if s["bam_check"] not in ("", "ok", "not checked"):
                bam_str = colorize(bam_str + " !", "1;31", use_color)
            bam_str = "     " + bam_str
        print(f"{s_name:<25} {tot_str:<14} {uniq_str:<20} {multi_str:<18} {rate_fmt}{bam_str}")
        total_input += s["total"]
        total_uniq += s["unique"]
        total_multi += s["multi"]

    print("-" * width)
    avg_rate = ((total_uniq + total_multi) / total_input * 100) if total_input > 0 else 0.0
    tot_in_str = format_number(total_input)
    tot_un_str = f"{format_number(total_uniq)} ({total_uniq / total_input * 100:.1f}%)" if total_input > 0 else "0"
    tot_mu_str = f"{format_number(total_multi)} ({total_multi / total_input * 100:.1f}%)" if total_input > 0 else "0"
    avg_clean = f"{avg_rate:6.2f}%"
    avg_col = colorize(avg_clean, "1;32" if avg_rate >= 70 else "1;33" if avg_rate >= 40 else "1;31", use_color)
    print(f"{'TOTAL / MEAN':<25} {tot_in_str:<14} {tot_un_str:<20} {tot_mu_str:<18} {avg_col}")
    print("=" * width + "\n")

    off = [s for s in stats if s["bam_check"] not in ("", "ok", "not checked")]
    if off:
        print(colorize("WARNING:", "1;33", use_color) + f" the BAM files of {len(off)} sample(s) hold a different number of reads than expected "
              f"from their FASTQ files (more than {BAM_TOLERANCE_PCT:g}% off): "
              + ", ".join(f"{s['sample']} ({s['bam_fastq_pct']:.2f}%, expected {s['bam_expected_pct']:.2f}%)" for s in off)
              + ". Check that FastQC and the aligner read the same files and that the alignment finished.\n")
    elif show_bam and all(s["bam_expected_pct"] is not None and s["bam_expected_pct"] < 100 for s in stats if s["bam_fastq_pct"] is not None):
        print("BAM/FASTQ: the BAM files hold the aligned reads only, so the percentage is the share of reads aligned.\n")

    if save_path:
        os.makedirs(os.path.dirname(os.path.abspath(save_path)), exist_ok=True)
        with open(save_path, "w", encoding="utf-8") as f:
            def opt(v, fmt="{}"):
                return "" if v is None else fmt.format(v)

            f.write("Sample\tTotal_Reads\tUniquely_Mapped_Reads\tUniquely_Mapped_Pct\tMulti_Mapped_Reads\tMulti_Mapped_Pct\tOverall_Rate_Pct"
                    "\tFASTQ_Reads\tBAM_Reads\tBAM_FASTQ_Pct\tBAM_Expected_Pct\tBAM_Check\n")
            for s in stats:
                f.write(f"{s['sample']}\t{s['total']}\t{s['unique']}\t{s['unique_pct']:.2f}\t{s['multi']}\t{s['multi_pct']:.2f}\t{s['overall_pct']:.2f}"
                        f"\t{opt(s['fastq'])}\t{opt(s['bam'])}\t{opt(s['bam_fastq_pct'], '{:.2f}')}\t{opt(s['bam_expected_pct'], '{:.2f}')}\t{s['bam_check']}\n")
            tot_fastq = sum(s["fastq"] for s in stats) if all(s["fastq"] for s in stats) else None
            tot_bam = sum(s["bam"] for s in stats) if all(s["bam"] is not None for s in stats) else None
            tot_pct = tot_bam * 100.0 / tot_fastq if tot_fastq and tot_bam is not None else None
            f.write(f"TOTAL_MEAN\t{total_input}\t{total_uniq}\t{(total_uniq/total_input*100) if total_input>0 else 0:.2f}\t{total_multi}\t{(total_multi/total_input*100) if total_input>0 else 0:.2f}\t{avg_rate:.2f}"
                    f"\t{opt(tot_fastq)}\t{opt(tot_bam)}\t{opt(tot_pct, '{:.2f}')}\t\t\n")


def main():
    parser = argparse.ArgumentParser(description="Display alignment percentage table per sample.")
    parser.add_argument("-d", "--dir", required=True, help="Analysis output directory.")
    parser.add_argument("-a", "--aligner", default="", help="Aligner name: star, hisat2, kallisto.")
    parser.add_argument("-s", "--save", default=None, help="Optional output TSV file path.")
    parser.add_argument("--no-color", action="store_true", help="Disable ANSI color output.")
    args = parser.parse_args()

    display_and_save_stats(args.dir, args.aligner, args.save, args.no_color)


if __name__ == "__main__":
    main()

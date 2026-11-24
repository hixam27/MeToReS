#!/usr/bin/env python3
"""peak_memory.py — peak memory of the heaviest steps, one sample, outside Snakemake.

For the resource table of the paper (Table S6). Runs four steps of the
pipeline on one sample with the commands, threads and settings of their
Snakefile rules, each in its own scratch folder, and records for each step:
elapsed time, CPU time, the peak resident memory of the largest process (the
maxrss the kernel reports to wait4, as GNU time -v does) and the peak of the
summed resident memory of the whole process tree (polled every --interval
seconds). It also reports the size on disk of each database in the config.

  eggnog     rule emapper_all_genes: eggNOG-mapper on the run's filtered
             proteins (emapper_<group_col>/filtered_proteins.fasta), 32 threads
  kaiju      rule kaiju_per_sample: the sample's rRNA-depleted reads, 14 threads
  megahit    rule individual_assembly (MEGAHIT only): the same reads,
             14 threads, --memory 100e9
  sortmerna  rule QC_rmrRNA (SortMeRNA only): the sample's trimmed read pairs
             against the run's index, 14 threads

The sample is the one with the most read pairs after trimming (from its
Trimmomatic log), so the peaks are those of the largest sample; --sample
overrides. Each step's working folder is deleted when the step succeeds; logs
are kept, and a step that succeeded is skipped on a rerun (--force reruns it). Trimmomatic (Java heap capped by -Xmx8g) and CD-HIT-EST (-M 32000)
have their memory limit in the command and are not measured. Elapsed times
here are for one job alone on the machine; the pipeline's times come from its
logs.

Run from the MeToReS folder, metores environment (about a day for the
largest ForHot sample, most of it SortMeRNA):
  nohup python validation/peak_memory.py --results results_forhot \\
      --samplesheet examples/forhot/samplesheet_forhot.csv --group_col group \\
      --out validation/forhot_peak_memory > forhot_peak_memory.log 2>&1 &

Outputs in --out: peak_memory.md (the table), <step>.json (one per step),
logs/<step>.log (the tool output).
"""
import argparse
import collections
import datetime
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time

import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.environ.get("METORES_HOME", os.path.dirname(HERE))   # as BASE_DIR in the Snakefile
PAGE = os.sysconf("SC_PAGE_SIZE")
STEPS = ["eggnog", "kaiju", "megahit", "sortmerna"]
# threads of the rules (Snakefile): emapper_all_genes 32, kaiju_per_sample 14,
# individual_assembly 14, QC_rmrRNA 14
THREADS = {"eggnog": 32, "kaiju": 14, "megahit": 14, "sortmerna": 14}
RULE = {"eggnog": "emapper_all_genes", "kaiju": "kaiju_per_sample",
        "megahit": "individual_assembly", "sortmerna": "QC_rmrRNA"}
TOOL = {"eggnog": "eggNOG-mapper (DIAMOND)", "kaiju": "Kaiju", "megahit": "MEGAHIT",
        "sortmerna": "SortMeRNA"}


def load_config(files):
    cfg = {}
    for f in files:
        with open(f) as fh:
            new = yaml.safe_load(fh) or {}
        for k, v in new.items():
            cfg[k] = {**cfg[k], **v} if isinstance(v, dict) and isinstance(cfg.get(k), dict) else v
    return cfg


def fmt(x):
    return x.format(base_dir=BASE) if isinstance(x, str) else x


def children_map():
    kids = collections.defaultdict(list)
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open(f"/proc/{d}/stat", "rb") as fh:
                s = fh.read()
            ppid = int(s[s.rindex(b")") + 2:].split()[1])
        except (OSError, ValueError, IndexError):
            continue
        kids[ppid].append(int(d))
    return kids


def tree_rss(root):
    """Summed and largest resident memory (bytes) of root and its descendants."""
    kids = children_map()
    todo, total, largest = [root], 0, 0
    while todo:
        p = todo.pop()
        todo.extend(kids.get(p, []))
        try:
            with open(f"/proc/{p}/statm") as fh:
                r = int(fh.read().split()[1]) * PAGE
        except (OSError, ValueError, IndexError):
            continue
        total += r
        largest = max(largest, r)
    return total, largest


def measure(cmd, log_path, interval):
    """Run cmd (bash) and return elapsed, CPU time, wait4 maxrss and polled peaks."""
    t0 = time.time()
    with open(log_path, "w") as log:
        log.write(f"+ {cmd}\n")
        log.flush()
        p = subprocess.Popen(["bash", "-c", cmd], stdout=log, stderr=subprocess.STDOUT)
        peak_sum = peak_one = 0
        while True:
            pid, status, ru = os.wait4(p.pid, os.WNOHANG)
            if pid:
                break
            s, one = tree_rss(p.pid)
            peak_sum, peak_one = max(peak_sum, s), max(peak_one, one)
            time.sleep(interval)
    p.returncode = os.waitstatus_to_exitcode(status)
    return {"exit": p.returncode, "elapsed_h": (time.time() - t0) / 3600,
            "cpu_h": (ru.ru_utime + ru.ru_stime) / 3600,
            "maxrss_gb": ru.ru_maxrss * 1024 / 1e9,          # ru_maxrss is in KiB on Linux
            "polled_sum_gb": peak_sum / 1e9, "polled_largest_gb": peak_one / 1e9}


def size_on_disk(path):
    """Apparent size in bytes of a file or folder (symlinks followed, hard links once)."""
    path = os.path.realpath(path)
    if os.path.isfile(path):
        return os.path.getsize(path)
    seen, total = set(), 0
    for root, _, files in os.walk(path, followlinks=True):
        for f in files:
            try:
                st = os.stat(os.path.join(root, f))
            except OSError:
                continue
            if (st.st_dev, st.st_ino) not in seen:
                seen.add((st.st_dev, st.st_ino))
                total += st.st_size
    return total


def read_pairs(results, sra):
    """Read pairs surviving Trimmomatic, from the rule's log (None if not found)."""
    try:
        with open(os.path.join(results, "reads", sra, f"{sra}_trimmomatic.log")) as fh:
            m = re.search(r"Both Surviving:\s*(\d+)", fh.read())
        return int(m.group(1)) if m else None
    except OSError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--configfile", nargs="+", default=[os.path.join(BASE, "config", "config.yaml")],
                    help="config file(s) with the database paths (later files override)")
    ap.add_argument("--sample", help="sra of the sample to use (default: most read pairs after trimming)")
    ap.add_argument("--steps", default=",".join(STEPS), help="comma-separated, from: " + ", ".join(STEPS))
    ap.add_argument("--interval", type=float, default=2.0, help="polling interval (s)")
    ap.add_argument("--force", action="store_true", help="rerun steps that already have a result")
    ap.add_argument("--keep", action="store_true", help="keep the steps' working folders")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    steps = [s.strip() for s in a.steps.split(",") if s.strip()]
    bad = [s for s in steps if s not in STEPS]
    if bad:
        sys.exit(f"unknown step(s): {', '.join(bad)}")
    R = os.path.abspath(a.results)
    os.makedirs(os.path.join(a.out, "logs"), exist_ok=True)
    work = os.path.abspath(os.path.join(a.out, "work"))
    cfg = load_config(a.configfile)

    # the sample
    ss = pd.read_csv(a.samplesheet)
    pairs = {str(s): read_pairs(R, str(s)) for s in ss["sra"]}
    if a.sample:
        sra = a.sample
        if sra not in pairs:
            sys.exit(f"--sample {sra}: not in the samplesheet")
    else:
        known = {s: n for s, n in pairs.items() if n is not None}
        if not known:
            sys.exit("no Trimmomatic logs with 'Both Surviving' found; give --sample")
        sra = max(known, key=known.get)
    trim = os.path.join(R, "reads", sra, "trimmed")
    t1 = os.path.join(trim, f"{sra}_clean_forward_paired.fastq.gz")
    t2 = os.path.join(trim, f"{sra}_clean_reverse_paired.fastq.gz")
    c1 = os.path.join(R, "reads", sra, "rmrRNA", f"{sra}_rmrRNA.fastq.1.gz")
    c2 = os.path.join(R, "reads", sra, "rmrRNA", f"{sra}_rmrRNA.fastq.2.gz")
    prot = os.path.join(R, f"emapper_{a.group_col}", "filtered_proteins.fasta")
    need = {"sortmerna": [t1, t2], "kaiju": [c1, c2], "megahit": [c1, c2], "eggnog": [prot]}
    missing = [f for s in steps for f in need[s] if not os.path.exists(f)]
    if missing:
        sys.exit("input(s) not found:\n  " + "\n  ".join(missing))

    smr, kj = cfg["sortmerna"], cfg["kaiju"]
    q = lambda x: shlex.quote(fmt(x))
    ulimit = 'ulimit -n 65536 2>/dev/null || ulimit -n "$(ulimit -Hn)" 2>/dev/null || true; set -e; '

    def command(step, wd):
        th = THREADS[step]
        if step == "eggnog":
            return (f"emapper.py -i {q(prot)} --output all_genes_emapper --output_dir {q(wd)} "
                    f"--data_dir {q(cfg['eggnog_db'])} -m diamond --cpu {th} --override")
        if step == "kaiju":
            return (f"{q(sys.executable)} {q(os.path.join(BASE, 'scripts', 'kaiju_process.py'))} sample "
                    f"-1 {q(c1)} -2 {q(c2)} -s {q(sra)} -o {q(wd)} -db {q(kj['db'])} "
                    f"-n {q(kj['nodes'])} -nm {q(kj['names'])} -t {th} -r {q(kj['rank'])}")
        if step == "megahit":
            return (f"megahit -1 {q(c1)} -2 {q(c2)} -o {q(os.path.join(wd, 'megahit_output'))} "
                    f"--min-contig-len 200 --k-min 21 --k-max 141 --k-step 12 -t {th} --memory 100e9")
        return (f"{q(smr['bin'])} --ref {q(smr['db'])} --reads {q(t1)} --reads {q(t2)} "
                f"--workdir {q(wd)} --idx-dir {q(smr['idx_dir'])} --index 0 "
                f"--aligned {q(os.path.join(wd, 'rRNA'))} --other {q(os.path.join(wd, 'non_rRNA'))} "
                f"--fastx --paired_in --out2 --threads {th}")

    # databases
    dbs = [("SortMeRNA reference (smr_v4.3 default)", smr["db"]),
           ("SortMeRNA index", smr["idx_dir"]),
           ("Kaiju index (.fmi)", kj["db"]),
           ("Kaiju nodes.dmp + names.dmp", None),
           ("eggNOG-mapper data (total)", cfg["eggnog_db"])]
    models = (cfg.get("ncrna_screen") or {}).get("models") or []
    if models:
        dbs.append(("ncRNA screen models (barrnap Rfam CMs)", os.path.dirname(fmt(models[0]))))
    res = cfg.get("resistance") or {}
    for label, key in [("CARD (card.json; resistance module)", "card_json"),
                       ("BacMet experimental (resistance module)", "bacmet_exp")]:
        if res.get(key) and os.path.exists(fmt(res[key])):
            dbs.append((label, res[key]))
    db_rows = []
    for label, path in dbs:
        if path is None:
            files = [fmt(kj["nodes"]), fmt(kj["names"])]
            size = sum(os.path.getsize(f) for f in files if os.path.exists(f))
            db_rows.append((label, os.path.dirname(files[0]), size))
            continue
        p = fmt(path)
        db_rows.append((label, p, size_on_disk(p) if os.path.exists(p) else None))
    egg = fmt(cfg["eggnog_db"])
    if os.path.isdir(egg):
        for e in sorted(os.listdir(egg)):
            s = size_on_disk(os.path.join(egg, e))
            if s >= 1e9:
                db_rows.append((f"  of which {e}", os.path.join(egg, e), s))

    def report():
        rows = {}
        for s in STEPS:
            f = os.path.join(a.out, f"{s}.json")
            if os.path.exists(f):
                rows[s] = json.load(open(f))
        known = sorted(n for n in pairs.values() if n is not None)
        mem = None
        try:
            with open("/proc/meminfo") as fh:
                mem = int(re.search(r"MemTotal:\s*(\d+)", fh.read()).group(1)) * 1024 / 1e9
        except (OSError, AttributeError):
            pass
        L = ["# Peak memory of the heaviest steps, one sample", "",
             f"Run: `{a.results}`. Sample `{sra}`: "
             + (f"{pairs[sra] / 1e6:.1f} M read pairs after trimming" if pairs.get(sra) else "read pairs unknown")
             + (f" (largest of {len(known)}; median {known[len(known) // 2] / 1e6:.1f} M)."
                if known and not a.sample else "."),
             f"Machine: {socket.gethostname()}, {os.cpu_count()} CPUs"
             + (f", {mem:.0f} GB RAM." if mem else "."), "",
             "| Step (rule) | Threads | Elapsed (h) | CPU (h) | Peak RSS, largest process (GB) | "
             "Peak RSS, whole job (GB, polled) | Exit |",
             "|---|---|---|---|---|---|---|"]
        for s in STEPS:
            if s in rows:
                r = rows[s]
                L.append(f"| {TOOL[s]} ({RULE[s]}) | {THREADS[s]} | {r['elapsed_h']:.2f} | {r['cpu_h']:.1f} | "
                         f"{r['maxrss_gb']:.1f} | {r['polled_sum_gb']:.1f} | {r['exit']} |")
            elif s in steps:
                L.append(f"| {TOOL[s]} ({RULE[s]}) | {THREADS[s]} | not run yet | | | | |")
        L += ["", "| Database | Path | Size on disk (GB) |", "|---|---|---|"]
        for label, p, size in db_rows:
            L.append(f"| {label} | `{p}` | {size / 1e9:.1f} |" if size is not None
                     else f"| {label} | `{p}` | not found |")
        L += ["",
              "Peak RSS, largest process: the maxrss of the step's largest process, as reported by the "
              "kernel to wait4 (the figure GNU `time -v` gives). Whole job: the highest sum of the "
              f"resident memory of all its processes, polled every {a.interval:g} s (pages shared between "
              "processes count more than once). GB = 10⁹ bytes. Commands, threads and settings as in the "
              "Snakefile rules named; MEGAHIT without the Prodigal step of its rule, SortMeRNA without "
              "the Trimmomatic step of its rule (Java heap capped at 8 GB by -Xmx8g). Each step ran "
              "alone; the commands are at the top of logs/<step>.log.", ""]
        with open(os.path.join(a.out, "peak_memory.md"), "w") as fh:
            fh.write("\n".join(L))
        return L

    report()
    for s in steps:
        res_f = os.path.join(a.out, f"{s}.json")
        if os.path.exists(res_f) and json.load(open(res_f)).get("exit") == 0 and not a.force:
            print(f"{s}: result exists, skipped (--force to rerun)", flush=True)
            continue
        wd = os.path.join(work, s)
        shutil.rmtree(wd, ignore_errors=True)
        os.makedirs(wd)
        cmd = ulimit + command(s, wd)
        print(f"{datetime.datetime.now():%Y-%m-%d %H:%M} {s}: {cmd}", flush=True)
        r = measure(cmd, os.path.join(a.out, "logs", f"{s}.log"), a.interval)
        r.update({"step": s, "rule": RULE[s], "threads": THREADS[s], "sample": sra, "command": cmd,
                  "finished": f"{datetime.datetime.now():%Y-%m-%d %H:%M}"})
        print(f"{r['finished']} {s}: exit {r['exit']}, {r['elapsed_h']:.2f} h, "
              f"largest process {r['maxrss_gb']:.1f} GB, whole job {r['polled_sum_gb']:.1f} GB", flush=True)
        with open(res_f, "w") as fh:
            json.dump(r, fh, indent=1)
        if r["exit"] == 0:
            if not a.keep:
                shutil.rmtree(wd, ignore_errors=True)
        else:
            print(f"{s}: failed; working folder kept in {wd}; see {a.out}/logs/{s}.log", flush=True)
    print("\n".join(report()))


if __name__ == "__main__":
    main()

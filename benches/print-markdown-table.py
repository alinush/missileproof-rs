#!/usr/bin/env python3
import sys, csv, re, math, os, json
from collections import defaultdict

HEADER = [
    "Scheme",
    "n",
    "Proving time (ms)",
    "Verify time (ms)",
    "Total time (ms)",
    "Proof size (bytes)",
]

BP_NAME = "Bulletproofs"
DE_NAME = "DeKART (BLS12-381)"
DE_MV_NAME = "multiv DeKART (BLS12-381)"
MP_NAME = "MissileProof (BLS12-381)"

BP_PROVE_ID = "range_prove"
BP_VERIFY_ID = "range_verify"
DE_PROVE_ID = "prove"
DE_VERIFY_ID = "verify"

bp_re = re.compile(r"batch=(\d+)_bits=(\d+)")
# Criterion may use / or _ in Parameter; proof_size is stored in criterion by the bench
de_re = re.compile(r"ell=(\d+)[/_]n=(\d+)(?:[/_]proof_size=(\d+))?")
# MissileProof: Group = "prove_ell=16" or "verify_ell=64", Id = "n=7"
mp_group_re = re.compile(r"(prove|verify)_ell=(\d+)")
mp_id_re = re.compile(r"n=(\d+)")


def bp_proof_size(n, ell):
    """Bulletproofs proof size = 32 * (9 + 2 log2(n·ell))"""
    return int(32 * (9 + 2 * math.log2(n * ell)))

def de_proof_size(n, ell):
    """DeKART proof size = (ell+5)*48 + (ell+4)*32"""
    return int((ell + 5) * 48 + (ell + 4) * 32)

def mp_proof_size(n, ell):
    """MissileProof proof size = 9*48 + 8*32 = 688 (constant)"""
    return 9 * 48 + 8 * 32

def read_rows(fp):
    reader = csv.DictReader(fp)
    for row in reader:
        for k in row:
            if isinstance(row[k], str):
                row[k] = row[k].strip()
        yield row

def parse_param_bulletproofs(param):
    m = bp_re.fullmatch(param)
    if not m: return None
    n = int(m.group(1))
    ell = int(m.group(2))
    return n, ell

def parse_param_dekart(param):
    """Returns (n, ell, proof_size_or_none). proof_size is present when stored by criterion (prove bench)."""
    m = de_re.search(param)  # search to allow extra text; fullmatch would require exact match
    if not m: return None
    ell = int(m.group(1))
    n = int(m.group(2))
    proof_size = int(m.group(3)) if (m.lastindex is not None and m.lastindex >= 3 and m.group(3)) else None
    return n, ell, proof_size


def parse_proof_size_from_folder(folder_path):
    """
    Extract proof_size from benchmark.json in the folder.
    folder_path should be relative to current directory (target/criterion).
    """
    for sub in ("base", "new"):
        benchmark_json = os.path.join(folder_path, sub, "benchmark.json")
        if os.path.exists(benchmark_json):
            try:
                with open(benchmark_json, "r") as f:
                    data = json.load(f)
                    if "function_id" in data:
                        m = re.search(r"proof_size=(\d+)", data["function_id"])
                        if m:
                            return int(m.group(1))
            except (json.JSONDecodeError, IOError, ValueError) as e:
                # If benchmark.json is missing or malformed, ignore and fall back to returning None.
                print(
                    f"Warning: could not parse proof_size from {benchmark_json}: {e}",
                    file=sys.stderr,
                )
    return None


def build_folder_map():
    """
    Build (group_prefix, n, ell) -> proof_size by scanning dekart* criterion folders
    for prove_ell=*_n=*_proof_size=* subfolders. Call from target/criterion.
    """
    folder_map = {}
    for entry in os.listdir("."):
        if not os.path.isdir(entry):
            continue
        if not (entry.startswith("dekart-rs") or entry.startswith("dekart_rs") or
                "dekart-multivar" in entry or "dekart_multivar" in entry):
            continue
        group_path = os.path.join(".", entry)
        for sub in os.listdir(group_path):
            subpath = os.path.join(group_path, sub)
            if not os.path.isdir(subpath) or not sub.startswith("prove_"):
                continue
            m = re.search(r"ell=(\d+)[/_]n=(\d+)[/_]proof_size=(\d+)", sub.replace("-", "_"))
            if not m:
                continue
            ell, n, proof_size = int(m.group(1)), int(m.group(2)), int(m.group(3))
            key = (entry, n, ell)
            folder_map[key] = (os.path.join(entry, sub), proof_size)
    return folder_map

def ns_to_ms(ns):
    return round(float(ns) / 1e6, 2)

def fmt_ms(x):
    return f"{x:,.2f}"

def fmt_ratio(r):
    return f"{r:.2f}x"

def fmt_int(x: int) -> str:
    return f"{x:,}"

GREEN  = 'color:#15803d'  # best (fastest / smallest)
YELLOW = 'color:#DAA520'  # middle (Goldenrod)
RED    = 'color:#dc2626'  # worst (slowest / largest)

def rank_color(val, all_vals):
    """
    Given a value and a list of all values being compared,
    return GREEN if best (smallest), RED if worst (largest), YELLOW if middle.
    For times: smallest = best. For sizes: smallest = best.
    """
    sorted_vals = sorted(set(all_vals))
    if len(sorted_vals) <= 1:
        return GREEN
    if val == sorted_vals[0]:
        return GREEN
    if val == sorted_vals[-1]:
        return RED
    return YELLOW

def decorate_ms(value_ms, all_vals):
    """Color a time value based on rank among all_vals (lower is better)."""
    color = rank_color(value_ms, all_vals)
    num_txt = fmt_ms(value_ms)
    if color == GREEN:
        return num_txt, f'<span style="{GREEN}; font-weight:700">{num_txt}</span>'
    elif color == RED:
        return num_txt, f'<span style="{RED}">{num_txt}</span>'
    else:
        return num_txt, f'<span style="{YELLOW}">{num_txt}</span>'

def decorate_size(value_bytes, all_vals):
    """Color a proof size based on rank among all_vals (lower is better)."""
    color = rank_color(value_bytes, all_vals)
    num_txt = fmt_int(value_bytes)
    if color == GREEN:
        return num_txt, f'<span style="{GREEN}; font-weight:700">{num_txt}</span>'
    elif color == RED:
        return num_txt, f'<span style="{RED}">{num_txt}</span>'
    else:
        return num_txt, f'<span style="{YELLOW}">{num_txt}</span>'

def next_pow2_ge(x: int) -> int:
    """Small helper: next power of two >= x."""
    if x <= 1:
        return 1
    p = 1
    while p < x:
        p <<= 1
    return p

def accumulate(rows, folder_map=None):
    """
    Build dicts keyed by (n, ell) -> {"prove": ns, "verify": ns, "proof_size": ...}
    separately for Bulletproofs and DeKART.
    If folder_map is provided (from build_folder_map when run from target/criterion),
    proof_size is filled from benchmark folders when not in CSV.
    """
    bp = defaultdict(dict)
    de = defaultdict(dict)
    de_mv = defaultdict(dict)
    mp = defaultdict(dict)
    ells_seen = set()

    for r in rows:
        group = r.get("Group", "")
        ident  = r.get("Id", "")
        param  = r.get("Parameter", "")
        mean_ns = r.get("Mean(ns)", "")

        if mean_ns == "" or mean_ns is None:
            continue
        try:
            mean_ns = float(mean_ns)
        except ValueError:
            continue

        if group == "bulletproofs":
            parsed = parse_param_bulletproofs(param)
            if not parsed: continue
            n, ell = parsed
            ells_seen.add(ell)
            if ident == BP_PROVE_ID:
                bp[(n, ell)]["prove"] = mean_ns
            elif ident == BP_VERIFY_ID:
                bp[(n, ell)]["verify"] = mean_ns

        elif "dekart-multivar" in group or "dekart_multivar" in group:
            parsed = parse_param_dekart(param)
            if not parsed: continue
            n, ell, proof_size = parsed
            ells_seen.add(ell)
            if ident == DE_PROVE_ID:
                de_mv[(n, ell)]["prove"] = mean_ns
                if proof_size is not None:
                    de_mv[(n, ell)]["proof_size"] = proof_size
                elif folder_map:
                    key = (group.replace("/", "_"), n, ell)
                    if key in folder_map:
                        de_mv[(n, ell)]["proof_size"] = folder_map[key][1]
            elif ident == DE_VERIFY_ID:
                de_mv[(n, ell)]["verify"] = mean_ns
        elif group.startswith("dekart"):
            parsed = parse_param_dekart(param)
            if not parsed: continue
            n, ell, proof_size = parsed
            ells_seen.add(ell)
            if ident == DE_PROVE_ID:
                de[(n, ell)]["prove"] = mean_ns
                if proof_size is not None:
                    de[(n, ell)]["proof_size"] = proof_size
                elif folder_map:
                    key = (group.replace("/", "_"), n, ell)
                    if key in folder_map:
                        de[(n, ell)]["proof_size"] = folder_map[key][1]
            elif ident == DE_VERIFY_ID:
                de[(n, ell)]["verify"] = mean_ns
        else:
            # MissileProof: Group = "prove_ell=16" or "verify_ell=64", Id = "n=7"
            gm = mp_group_re.match(group)
            if not gm: continue
            phase = gm.group(1)  # "prove" or "verify"
            ell = int(gm.group(2))
            im = mp_id_re.match(ident)
            if not im: continue
            n = int(im.group(1))
            ells_seen.add(ell)
            if phase == "prove":
                mp[(n, ell)]["prove"] = mean_ns
            elif phase == "verify":
                mp[(n, ell)]["verify"] = mean_ns

    return bp, de, de_mv, mp, sorted(ells_seen)

def make_rows_for_ell(bp_map, de_map, de_mv_map, mp_map, ell):
    """
    For each n (across all schemes), emit BP row, DeKART row, MissileProof row when present.
    Ratios are computed vs Bulletproofs at the *next power of two* batch size.
    """
    bp_ns = sorted(n for (n,e),dv in bp_map.items() if e==ell and "prove" in dv and "verify" in dv)
    de_ns = sorted(n for (n,e),dv in de_map.items() if e==ell and "prove" in dv and "verify" in dv)
    de_mv_ns = sorted(n for (n,e),dv in de_mv_map.items() if e==ell and "prove" in dv and "verify" in dv)
    mp_ns = sorted(n for (n,e),dv in mp_map.items() if e==ell and "prove" in dv and "verify" in dv)

    bp_vals = {}
    for n in bp_ns:
        dv = bp_map[(n, ell)]
        p = ns_to_ms(dv["prove"]); v = ns_to_ms(dv["verify"]); t = round(p+v, 2)
        bp_vals[n] = (p, v, t)
    de_vals = {}
    for n in de_ns:
        dv = de_map[(n, ell)]
        p = ns_to_ms(dv["prove"]); v = ns_to_ms(dv["verify"]); t = round(p+v, 2)
        de_vals[n] = (p, v, t)
    de_mv_vals = {}
    for n in de_mv_ns:
        dv = de_mv_map[(n, ell)]
        p = ns_to_ms(dv["prove"]); v = ns_to_ms(dv["verify"]); t = round(p+v, 2)
        de_mv_vals[n] = (p, v, t)
    mp_vals = {}
    for n in mp_ns:
        dv = mp_map[(n, ell)]
        p = ns_to_ms(dv["prove"]); v = ns_to_ms(dv["verify"]); t = round(p+v, 2)
        mp_vals[n] = (p, v, t)

    # For each group of (BP at next-pow2, DeKART at n, MissileProof at n),
    # rank prove/verify/total/size across all present schemes: green=best, yellow=middle, red=worst.
    # BP n-values are powers of 2; DeKART/MissileProof use n=1,3,7,...,2047.
    # We compare DeKART/MP at n against BP at next_pow2(n+1).

    all_de_n = sorted(set(de_ns) | set(de_mv_ns) | set(mp_ns))
    out = []

    for n in all_de_n:
        baseline_n = next_pow2_ge(n + 1)

        # Collect (name, prove, verify, total, size) for all present schemes
        entries = []
        if baseline_n in bp_vals:
            bp_p, bp_v, bp_t = bp_vals[baseline_n]
            bp_s = bp_proof_size(baseline_n, ell)
            entries.append((BP_NAME, baseline_n, bp_p, bp_v, bp_t, bp_s))
        if n in de_ns:
            de_p, de_v, de_t = de_vals[n]
            dv = de_map[(n, ell)]
            de_s = dv.get("proof_size") or de_proof_size(n, ell)
            entries.append((DE_NAME, n, de_p, de_v, de_t, de_s))
        if n in de_mv_ns:
            mv_p, mv_v, mv_t = de_mv_vals[n]
            dv_mv = de_mv_map[(n, ell)]
            mv_s = dv_mv.get("proof_size") or de_proof_size(n, ell)
            entries.append((DE_MV_NAME, n, mv_p, mv_v, mv_t, mv_s))
        if n in mp_ns:
            mp_p, mp_v, mp_t = mp_vals[n]
            mp_s = mp_proof_size(n, ell)
            entries.append((MP_NAME, n, mp_p, mp_v, mp_t, mp_s))

        if not entries:
            continue

        # Collect all values for ranking
        all_p = [e[2] for e in entries]
        all_v = [e[3] for e in entries]
        all_t = [e[4] for e in entries]
        all_s = [e[5] for e in entries]

        for name, display_n, p, v, t, s in entries:
            p_disp, p_rend = decorate_ms(p, all_p)
            v_disp, v_rend = decorate_ms(v, all_v)
            t_disp, t_rend = decorate_ms(t, all_t)
            s_disp, s_rend = decorate_size(s, all_s)
            out.append({
                "Scheme": name,
                "n": str(display_n),
                "p_display": p_disp, "p_render": p_rend,
                "v_display": v_disp, "v_render": v_rend,
                "t_display": t_disp, "t_render": t_rend,
                "s_display": s_disp, "s_render": s_rend,
            })

    return out

def padded_table(rows):
    """
    Compute widths from the plain display strings, then emit
    padded Markdown rows with the render strings (HTML-styled).
    """
    cols = HEADER
    display_map = {
        "Scheme": "Scheme",
        "n": "n",
        "Proving time (ms)": "p_display",
        "Verify time (ms)":  "v_display",
        "Total time (ms)":   "t_display",
        "Proof size (bytes)": "s_display",
    }
    render_map = {
        "Scheme": "Scheme",
        "n": "n",
        "Proving time (ms)": "p_render",
        "Verify time (ms)":  "v_render",
        "Total time (ms)":   "t_render",
        "Proof size (bytes)": "s_render",
    }

    widths = {c: len(c) for c in cols}
    for r in rows:
        for c in cols:
            widths[c] = max(widths[c], len(str(r.get(display_map[c], ""))))

    left_cols = {"Scheme", "n", "Proof size (bytes)"}
    right_cols = {"Proving time (ms)", "Verify time (ms)", "Total time (ms)"}

    def pad(c, s, align):
        s = str(s)
        if align == "right":
            return " " + s.rjust(widths[c]) + " "
        return " " + s.ljust(widths[c]) + " "

    header_line = "|" + "|".join(pad(c, c, "left") for c in cols) + "|"
    sep_line    = "|" + "|".join("-" * (widths[c] + 2) for c in cols) + "|"

    body_lines = []
    for r in rows:
        cells = []
        for c in cols:
            align = "right" if c in right_cols else "left"
            # use display to compute width, render for content
            content = r.get(render_map[c], "")
            cells.append(pad(c, content, align))
        body_lines.append("|" + "|".join(cells) + "|")

    return "\n".join([header_line, sep_line] + body_lines)

def main():
    # Read CSV from file or stdin
    if len(sys.argv) > 1 and sys.argv[1] != "-":
        with open(sys.argv[1], newline="") as f:
            rows = list(read_rows(f))
    else:
        rows = list(read_rows(sys.stdin))

    # When run from target/criterion, proof_size can be read from benchmark folders
    folder_map = build_folder_map()
    bp_map, de_map, de_mv_map, mp_map, ells = accumulate(rows, folder_map=folder_map)

    first = True
    for ell in ells:
        tbl_rows = make_rows_for_ell(bp_map, de_map, de_mv_map, mp_map, ell)
        if not tbl_rows:
            continue
        if not first:
            print()
        first = False
        print(f"#### $\\ell = {ell}$ numbers\n")
        print(padded_table(tbl_rows))

if __name__ == "__main__":
    main()
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

START = "ATG"
STOPS = {"TAA", "TAG", "TGA"}

def clean_sequence(raw: str) -> str:
    lines = [line.strip() for line in raw.splitlines() if line.strip() and not line.startswith(">")]
    seq = "".join(lines).upper().replace(" ", "").replace("\t", "")
    invalid = sorted(set(seq) - set("ACGTN"))
    if not seq:
        raise ValueError("La séquence est vide.")
    if invalid:
        raise ValueError(f"Caractères non valides : {', '.join(invalid)}. Utilisez A, C, G, T ou N.")
    return seq

def sequence_summary(seq: str) -> dict:
    counts = {b: seq.count(b) for b in "ATGC"}
    return {"length": len(seq), **counts, "gc_percent": gc_fraction(seq) * 100}

def find_orfs(seq: str, min_aa: int = 1) -> list:
    """Find every ATG-to-first in-frame stop ORF in all six frames.
    Coordinates are 1-based inclusive on the original input sequence.
    """
    results = []
    strands = [("+", seq), ("-", str(Seq(seq).reverse_complement()))]
    for strand, oriented in strands:
        for frame in range(3):
            starts = []
            for pos in range(frame, len(oriented) - 2, 3):
                codon = oriented[pos:pos+3]
                if codon == START:
                    starts.append(pos)
                if codon in STOPS:
                    for start in starts:
                        aa_len = (pos - start) // 3
                        if aa_len >= min_aa:
                            if strand == "+":
                                start_1, end_1 = start + 1, pos + 3
                            else:
                                start_1, end_1 = len(seq) - (pos + 3) + 1, len(seq) - start
                            results.append({
                                "strand": strand,
                                "frame": (frame + 1) if strand == "+" else -(frame + 1),
                                "start": min(start_1, end_1),
                                "end": max(start_1, end_1),
                                "length_nt": pos - start + 3,
                                "length_aa": aa_len,
                                "start_codon": START,
                                "stop_codon": codon,
                                "protein_candidate": "Candidate" if aa_len >= 100 else "À examiner"
                            })
                    starts = []
    return sorted(results, key=lambda x: (x["strand"], x["start"], x["end"]))

def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))

def find_promoters(seq: str, max_mismatches: int = 1) -> list:
    """Search consensus boxes on both strands and pair -35/-10 boxes."""
    results = []
    for strand, oriented in [("+", seq), ("-", str(Seq(seq).reverse_complement()))]:
        box35, box10 = "TTGACA", "TATAAT"
        hits35, hits10 = [], []
        for i in range(len(oriented) - 5):
            w = oriented[i:i+6]
            d35, d10 = hamming(w, box35), hamming(w, box10)
            if d35 <= max_mismatches:
                hits35.append((i, w, d35))
            if d10 <= max_mismatches:
                hits10.append((i, w, d10))
        for p35, s35, d35 in hits35:
            for p10, s10, d10 in hits10:
                spacer = p10 - (p35 + 6)
                if 15 <= spacer <= 19:
                    if strand == "+":
                        start = p35 + 1
                        end = p10 + 6
                    else:
                        start = len(seq) - (p10 + 6) + 1
                        end = len(seq) - p35
                    results.append({
                        "strand": strand, "start": start, "end": end,
                        "box35": s35, "box35_mismatches": d35,
                        "box10": s10, "box10_mismatches": d10,
                        "spacer_nt": spacer
                    })
    return results

def find_sd_sites(seq: str) -> list:
    results = []
    for strand, oriented in [("+", seq), ("-", str(Seq(seq).reverse_complement()))]:
        for i in range(len(oriented) - 5):
            if oriented[i:i+6] != "AGGAGG":
                continue
            for gap in (7, 8, 9):
                atg_pos = i + 6 + gap
                if oriented[atg_pos:atg_pos+3] == "ATG":
                    if strand == "+":
                        sd_start, sd_end = i + 1, i + 6
                        atg_start = atg_pos + 1
                    else:
                        sd_start = len(seq) - (i + 6) + 1
                        sd_end = len(seq) - i
                        atg_start = len(seq) - atg_pos - 2
                    results.append({
                        "strand": strand, "sd_start": sd_start, "sd_end": sd_end,
                        "SD": "AGGAGG", "gap_nt": gap, "ATG_start": atg_start
                    })
    return results

def find_rho_independent_terminators(seq: str, min_stem: int = 5, min_poly_t: int = 5) -> list:
    """Heuristic inverted-repeat + poly-T scan on each oriented strand."""
    results = []
    for strand, oriented in [("+", seq), ("-", str(Seq(seq).reverse_complement()))]:
        n = len(oriented)
        for left in range(n):
            for stem_len in range(min_stem, min(12, (n-left)//2) + 1):
                left_arm = oriented[left:left+stem_len]
                if len(left_arm) != stem_len:
                    continue
                rc = str(Seq(left_arm).reverse_complement())
                for loop_len in range(3, 9):
                    right = left + stem_len + loop_len
                    right_end = right + stem_len
                    if right_end + min_poly_t > n:
                        continue
                    if oriented[right:right_end] != rc:
                        continue
                    tail = oriented[right_end:right_end+min_poly_t+4]
                    t_run = 0
                    for ch in tail:
                        if ch == "T":
                            t_run += 1
                        else:
                            break
                    if t_run >= min_poly_t:
                        if strand == "+":
                            start, end = left + 1, right_end + t_run
                        else:
                            start, end = n - (right_end + t_run) + 1, n - left
                        results.append({
                            "strand": strand, "start": start, "end": end,
                            "stem_length": stem_len, "loop_length": loop_len,
                            "polyT_length": t_run, "hairpin_candidate": left_arm + "..." + rc
                        })
    # Deduplicate identical coordinates and retain strongest stem
    unique = {}
    for row in results:
        key = (row["strand"], row["start"], row["end"])
        if key not in unique or row["stem_length"] > unique[key]["stem_length"]:
            unique[key] = row
    return list(unique.values())

def rank_orfs(orfs: list) -> list:
    """Transparent heuristic ranking; not a biological proof."""
    ranked = []
    for row in orfs:
        item = dict(row)
        score = min(item["length_aa"] / 100, 2.0)
        # Mark as longer candidate, without pretending to have a validated probability.
        item["heuristic_score"] = round(score, 2)
        ranked.append(item)
    return sorted(ranked, key=lambda x: (x["heuristic_score"], x["length_aa"]), reverse=True)

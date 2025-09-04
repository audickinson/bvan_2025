import pickle
from pathlib import Path

# --- Paths ---
pos_file = Path("/Users/sdbg/Desktop/.Bvan_2020_0761_1108.v1.softmasked/EcoRI-SbfI.pos")
output_bed = Path("/Users/sdbg/Desktop/valid_ddrad_fragments.bed")

# --- Load .pos file ---
with open(pos_file, "rb") as f:
    pos_dict = pickle.load(f)

# --- Filtering logic ---
valid_fragments = []

for chrom, data in pos_dict.items():
    if chrom == "metadata":
        continue

    positions = data.get("fragment_positions", [])
    enzyme_pairs = data.get("enzyme_end_positions", [])

    for frag, ends in zip(positions, enzyme_pairs):
        if ends is None or "None" in ends:
            continue
        if sorted(ends) != ["EcoRI", "SbfI"]:
            continue
        frag_len = frag[1] - frag[0]
        if not (300 <= frag_len <= 400):
            continue
        valid_fragments.append((chrom, frag[0], frag[1]))

# --- Write to BED ---
with open(output_bed, "w") as outbed:
    for chrom, start, end in valid_fragments:
        outbed.write(f"{chrom}\t{start}\t{end}\n")

print(f"Wrote {len(valid_fragments)} valid ddRAD fragments to: {output_bed}")
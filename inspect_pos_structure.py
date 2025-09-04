import pickle

# Load the .pos file
with open("/Users/sdbg/Desktop/.Bvan_2020_0761_1108.v1.softmasked/EcoRI-SbfI.pos", "rb") as f:
    pos_dict = pickle.load(f)

# Skip metadata and inspect first true chromosome
chrom_keys = [k for k in pos_dict.keys() if k != "metadata"]

first_chrom = chrom_keys[0]
print(f"Chromosome: {first_chrom}")
print("Top-level keys:", list(pos_dict[first_chrom].keys()))
print("Example entry:")
print(pos_dict[first_chrom])
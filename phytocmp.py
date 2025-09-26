#!/usr/bin/env python3

import argparse
import collections
import csv
import math
import re
import statistics


COEFFS_MAPPING = {1: 1, 2: 3, 3: 7, 4: 15, 5: 25}
def convert_coeff(value, mode="log", strict=False):
    if value is None:
        return None
    v = str(value).strip().lower()
    if v == "":
        return None
    v = v.strip("()[]{}").strip()

    # Traiter les symboles faibles en début de chaine, même si annotés (ex: '+ *cf', '+')
    # probleme : un coeff noté 'inconnu' renvoi 0.5
    if v.startswith(("+", "r", "i")):
        return 0.5 if mode == "linear" else 0.1

    # Essayer d’extraire un entier au début de la chaîne (ex: '3 *cf', '4')
    m = re.match(r"(\d+)", v)
    iv = None
    if m:
        iv = int(m.group(1))
    if iv not in COEFFS_MAPPING:
        if strict:
            raise ValueError(f"Coefficient inconnu: {value}")
        print(f"[WARN] Coefficient inconnu '{value}' : fallback sur 1")
        return 1

    if mode == "linear":
        return iv
    elif mode == "log":
        return COEFFS_MAPPING.get(iv, iv)
    raise ValueError(f"Mode de transformation de coefficient inconnu : {mode}")

def jaccard(a, b):
    sp_a, sp_b = set(a.keys()), set(b.keys())
    inter = len(sp_a & sp_b)
    union = len(sp_a | sp_b)
    return 1 - inter / union if union else 1.0

def sorensen(a, b):
    sp_a, sp_b = set(a.keys()), set(b.keys())
    inter = len(sp_a & sp_b)
    return 1 - (2 * inter) / (len(sp_a) + len(sp_b)) if (len(sp_a) + len(sp_b)) else 1.0

def bray_curtis(a, b):
    species = set(a.keys()) | set(b.keys())
    num, den = 0, 0
    for sp in species:
        va, vb = a.get(sp, 0), b.get(sp, 0)
        if va is None or vb is None:
            raise ValueError("Abondance manquante pour Bray-Curtis")
        num += abs(va - vb)
        den += va + vb
    return num / den if den else 1.0

def hellinger(a, b):
    species = set(a.keys()) | set(b.keys())
    sum_a, sum_b = sum(v for v in a.values() if v is not None), sum(v for v in b.values() if v is not None)
    if sum_a == 0 or sum_b == 0:
        return 1.0
    dist2 = 0
    for sp in species:
        va, vb = a.get(sp, 0), b.get(sp, 0)
        if va is None or vb is None:
            raise ValueError("Abondance manquante pour Hellinger")
        dist2 += (math.sqrt(va / sum_a) - math.sqrt(vb / sum_b)) ** 2
    return math.sqrt(dist2)

DIST_FUNCS = {
    "jaccard": jaccard,
    "sorensen": sorensen,
    "braycurtis": bray_curtis,
    "hellinger": hellinger,
}

def open_csv(path):
    return open(path, newline="", encoding="latin-1")

def read_csv(path, skip_header=False):
    with open(path, newline="", encoding="latin-1") as f:
        # Détecter le délimiteur (',' ou ';') sur un échantillon
        sample = f.read(4096)
        f.seek(0)
        delim = ',' if sample.count(',') >= sample.count(';') else ';'
        reader = csv.reader(f, delimiter=delim)
        if skip_header:
            next(reader)
        for row in reader:
            if not row:
                continue
            yield row

def parse_releve(path, coeff_mode, distance):
    species = {}
    for row in read_csv(path, skip_header=True):
        sp = row[0].strip()
        if not sp:
            continue
        if row[1].strip():
            species[sp] = convert_coeff(row[1].strip(), mode=coeff_mode, strict=True)
        else:
            if distance in ["braycurtis", "hellinger"]:
                raise ValueError(f"Abondance manquante pour {sp} requise avec {distance}")
            species[sp] = 1  # présence par défaut pour les distances binaires
    return species

def parse_base(path, coeff_mode="log"):
    rows = list(read_csv(path))

    def find_line(label):
        return next(idx for idx, row in enumerate(rows) if row[0] == label)

    try:
        syntaxon_line = find_line("Syntaxon")
        uuid_line = find_line("id releve permanent")
        taxon_line = find_line("taxon")
    except:
        raise ValueError("Fichier mal formaté : 'Syntaxon' / 'id releve permanent' / 'taxon' manquants")

    syntaxons = rows[syntaxon_line][3:]
    uuids = rows[uuid_line][3:]

    base = []
    for col, (syn, uid) in enumerate(zip(syntaxons, uuids)):
        if not syn:  # ignorer relevés sans syntaxon
            continue
        species = {}
        for row in rows[taxon_line + 1:]:
            sp = row[0] if row else ""
            if not sp:
                continue
            val = ""
            if len(row) > col + 3:
                val = row[col + 3]
            if val:
                conv = convert_coeff(val, mode=coeff_mode, strict=False)
                if conv is not None:
                    species[sp] = conv
        base.append({"id": uid, "syntaxon": syn, "species": species})
    return base

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", default="base.csv", help="CSV de la base de relevés (défaut: base.csv)")
    parser.add_argument("releve", help="CSV du relevé à comparer")
    parser.add_argument("--distance", choices=DIST_FUNCS.keys(), default="sorensen")
    parser.add_argument("--top", type=int, default=15)
    parser.add_argument("--coeffs", choices=["linear", "log"], default="log")
    parser.add_argument("--print", help="Afficher les top X relevés les plus proches", action="store_true")
    args = parser.parse_args()

    # Parsing du relevé. On considère que les coeffs sont exprimés en braun-blanquet
    query_species = parse_releve(args.releve, "linear", args.distance)

    # Parsing de la base de relevés
    base = parse_base(args.base, coeff_mode=args.coeffs)
    print(f"[LOG] Base de données chargée en mémoire")

    # Trie de la base de relevés
    dist_func = DIST_FUNCS[args.distance]
    scored = []
    for r in base:
        try:
            d = dist_func(query_species, r["species"])
        except ValueError:
            print(f"[WARN] Impossible de calculer la distance '{args.distance}' avec le relevé {r['id']}")
            continue
        scored.append((d, r))
    scored.sort(key=lambda x: x[0])
    topn = scored[: args.top]

    # Affichage
    def print_table(items):
        maxlen = max(len(k) for k, _ in items)
        for k, v in items:
            print(f"  {k.ljust(maxlen)}    {v}")

    if args.print:
        for d, r in topn:
            print(f"Relevé: {r['id']} | Syntaxon: {r['syntaxon']} | Distance: {d:.3f}")
            print_table(r["species"].items())
            print()

    # Synthèse triée par médiane de distances croissantes
    syntaxons = collections.defaultdict(list)
    for d, r in topn:
        syntaxons[r["syntaxon"]].append(d)
    synthese = sorted(
        (
            (f"{s}: {len(syntaxons[s])}", round(statistics.median(syntaxons[s]), 3))
            for s in syntaxons
        ),
        key=lambda x: x[1],
    )
    print("Syntaxons proches:")
    print_table(synthese)

if __name__ == "__main__":
    main()

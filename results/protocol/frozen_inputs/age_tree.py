"""Shared helpers: slugs, manifest lookup, divergence tree (approximate calibrated node ages, Ma)."""
import csv, json, re, gzip, os

def slug(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")

def load_panel(path="/work/panel_selected.tsv"):
    return list(csv.DictReader(open(path), delimiter="\t"))

def url_index(manifest="/work/dataset_manifest.json"):
    d = {}
    for e in json.load(open(manifest)):
        u = (e.get("request") or {}).get("url")
        if u and e.get("dataset_path"):
            d[u] = e["dataset_path"]
    return d

def find_file(idx, row, suffix):
    return idx.get(f"{row['base_url']}/{row['base_name']}_{suffix}")

def opener(p):
    with open(p, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)

def fasta(path):
    name, buf = None, []
    with opener(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = ln[1:].rstrip("\n"), []
            else:
                buf.append(ln.strip())
    if name is not None:
        yield name, "".join(buf)

# Node ages (Ma) are approximate literature consensus values; they define the calibration of age
# classes and are recorded in age_evidence.json with their uncertainty (several tens of Ma deep in the tree).
def T(age, *ch):
    return (age, list(ch))

OS, OB = "Oryza_sativa", "Oryza_brachyantha"
POACEAE = T(55, T(50, "Brachypodium_distachyon", T(8, OS, OB)),
            T(25, "Setaria_italica", T(12, "Zea_mays", "Sorghum_bicolor")))
COMMELINID = T(110, T(70, "Elaeis_guineensis", "Phoenix_dactylifera"),
               T(105, "Musa_acuminata", T(100, "Ananas_comosus", POACEAE)))
MONOCOT = T(130, "Acorus_tatarinowii",
            T(115, T(110, "Spirodela_polyrhiza", "Zostera_marina"),
              T(112, "Asparagus_officinalis", COMMELINID)))
FABIDS = T(105,
           T(70, "Populus_trichocarpa", T(55, "Ricinus_communis", "Manihot_esculenta")),
           T(100,
             T(54, T(40, "Medicago_truncatula", "Lotus_japonicus"),
               T(19, "Glycine_max", T(8, "Phaseolus_vulgaris", "Vigna_unguiculata"))),
             T(93, T(70, "Fragaria_vesca", T(50, "Prunus_persica", "Malus_domestica")),
               T(10, "Cucumis_sativus", "Cucumis_melo"))))
BRASS = T(70, "Carica_papaya",
          T(24, T(0.1, "Brassica_napus", "Brassica_rapa"),
            T(9, "Capsella_rubella", T(6, "Arabidopsis_thaliana", "Arabidopsis_lyrata"))))
MALVIDS = T(105, "Eucalyptus_grandis",
            T(100, BRASS, T(97, T(60, "Gossypium_raimondii", "Theobroma_cacao"), "Citrus_sinensis")))
ROSIDS = T(108, FABIDS, MALVIDS)
SOLAN = T(70, "Ipomoea_nil", T(24, "Nicotiana_tabacum", T(19, "Capsicum_annuum",
          T(8, "Solanum_lycopersicum", "Solanum_tuberosum"))))
LAMIIDS = T(90, "Coffea_canephora", T(85, T(60, "Sesamum_indicum", "Erythranthe_guttata"), SOLAN))
CAMPAN = T(90, "Daucus_carota", T(35, "Lactuca_sativa", "Helianthus_annuus"))
ERICALES = T(90, "Actinidia_chinensis", T(75, "Camellia_sinensis",
             T(45, "Rhododendron_simsii", "Vaccinium_darrowii")))
ASTERIDS = T(110, ERICALES, T(100, LAMIIDS, CAMPAN))
CARYO = T(30, "Beta_vulgaris", T(15, "Spinacia_oleracea", "Chenopodium_quinoa"))
EUDICOT = T(125, "Aquilegia_coerulea", T(123, "Nelumbo_nucifera",
            T(120, T(117, "Vitis_vinifera", ROSIDS), T(115, CARYO, ASTERIDS))))
ANGIO = T(200, "Amborella_trichopoda", T(190, "Nymphaea_colorata",
          T(175, "Liriodendron_chinense", T(150, MONOCOT, EUDICOT))))
EMBRYO = T(500, "Marchantia_polymorpha", T(480, "Physcomitrium_patens",
           T(430, "Selaginella_moellendorffii",
             T(380, T(300, "Azolla_filiculoides", "Ceratopteris_richardii"), ANGIO))))
TREE = T(1000, T(200, "Chlamydomonas_reinhardtii", "Volvox_carteri"),
         T(900, "Klebsormidium_nitens", T(750, "Chara_braunii", EMBRYO)))

def divergence_table():
    """dict (a,b)->Ma for every leaf pair (age of the last common node)."""
    D = {}
    def rec(n):
        if isinstance(n, str):
            return [n]
        groups = [rec(c) for c in n[1]]
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                for a in groups[i]:
                    for b in groups[j]:
                        D[(a, b)] = D[(b, a)] = n[0]
        return [l for g in groups for l in g]
    rec(TREE)
    return D

if __name__ == "__main__":
    D = divergence_table()
    print(len(set(a for a, _ in D)), "species in tree")

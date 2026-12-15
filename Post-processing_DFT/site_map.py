# PDB heme -> site label, listed in wire (site) order
SITES = {
    "OmcE": {"301C": "4′", "304D": "1", "303D": "2", "302D": "3", "301D": "4"},
    "OmcS": {"506A": "1", "501A": "2", "502A": "3", "504A": "4", "503A": "5", "505A": "6",
             "506C": "1′"},
    "OmcZ": {"302B": "8′", "308C": "1", "305C": "2", "307C": "3", "306C": "4", "304C": "5",
             "301C": "6", "303C": "7", "302C": "8"},
}
# heme pairs (heme1, heme2) in the order shown in the SI; heme1 is the lower site.
# OmcZ: long path 3-4-5 first, then the short-path bond 3-5.
PAIRS = {
    "OmcE": [("301C", "304D"), ("304D", "303D"), ("303D", "302D"), ("302D", "301D")],
    "OmcS": [("506A", "501A"), ("501A", "502A"), ("502A", "504A"), ("504A", "503A"),
             ("503A", "505A"), ("505A", "506C")],
    "OmcZ": [("302B", "308C"), ("308C", "305C"), ("305C", "307C"), ("307C", "306C"),
             ("306C", "304C"), ("307C", "304C"), ("304C", "301C"), ("301C", "303C"),
             ("303C", "302C")],
}


def site(protein, heme):
    """'1', "4′", ... ; also accepts run names such as '503A-vdW'."""
    return SITES[protein][heme[:4]]


def pair_label(protein, a, b):
    return f"{site(protein, a)}–{site(protein, b)}"


def order(protein):
    return list(SITES[protein])

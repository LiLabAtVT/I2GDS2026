#!/usr/bin/env python
"""Step 04: Build species metadata + habitat labels by reconciling three author sources:
  (a) Supplementary Data 4 (sheet S4)  -- habitat + phylum, the paper's stated species table
  (b) species_group.txt (Fig3 source)   -- fresh_water / sea_water / outgroup (45 species)
  (c) 'species' row of surSigExp-all.txt -- binary 0/1 (1 = salt) for all 46 species
Output: data/processed/species_metadata.tsv, results/label_concordance.tsv
"""
import re, pandas as pd, numpy as np
ws = lambda x: re.sub(r"\s+", " ", str(x).replace("\xa0", " ")).strip()
P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
FIG3 = f"{P}/data/raw/supplementary/source_data/8-Source_Data_and_code/Fig3_data_and_code"
XL = f"{P}/data/raw/supplementary/41467_2026_68287_MOESM3_ESM.xlsx"

# matrix column -> Supplementary Data 4 species name (manual mapping, checked by eye)
col2s4 = {
 "Auxenochlorella_protothecoides_0710": "Auxenochlorella protothecoides 0710",
 "Auxenochlorella_protothecoides_UTEX-25": "Auxenochlorella protothecoides UTEX-25",
 "Bathycoccus_prasinos_RCC1105": "Bathycoccus prasinos RCC1105",
 "Botryococcus_braunii": "Botryococcus braunii Race B (Showa)",
 "Chara_braunii": "Chara braunii", "Chlorokybus_atmophyticus": "Chlorokybus atmophyticus",
 "Chlamydomonas_eustigma": "Chlamydomonas eustigma", "Chlorella_sp._A99": "Chlorella sp. A99",
 "Chlorella_sorokiniana_DOE1412": "Chlorella sorokiniana DOE1412", "Chlorella_sorokiniana_1228": "Chlorella sorokiniana 1228",
 "Chlorella_sorokiniana_1230": "Chlorella sorokiniana 1230", "Chlorella_sorokiniana_1602": "Chlorella sorokiniana 1602",
 "FACHB-9": "Chlorella pyrenoidosa FACHB-9", "Chlamydomonas_reinhardtii": "Chlamydomonas reinhardtii",
 "Coccomyxa_subellipsoidea_C-169": "Coccomyxa subellipsoidea C-169", "Cyanophora_paradoxa_CCMP329": "Cyanophora paradoxa CCMP329",
 "Dunaliella_salina": "Dunaliella salina", "Enallax_costatus_CCAP_276/31": "Enallax costatus CCAP 276/31",
 "Flechtneria_rotunda_SEV3-VF49": "Flechtneria rotunda SEV3-VF49", "Gonium_pectorale_NIES-2863": "Gonium pectorale NIES-2863",
 "Haematococcus_lacustris": "Haematococcus lacustris", "Helicosporidium_sp._ATCC_50920": "Helicosporidium sp. ATCC 50920",
 "Klebsormidium_nitens_NIES-2285": "Klebsormidium nitens NIES-2285", "Mesostigma_viride_CCAC_1140": "Mesostigma viride CCAC 1140",
 "Micromonas_commoda_NOUM17": "Micromonas commoda NOUM17", "Micractinium_conductrix_SAG241": "Micractinium conductrix SAG241",
 "Micromonas_pusilla_CCMP1545": "Micromonas pusilla CCMP1545", "Monoraphidium_neglectum_strain-SAG-48-87": "Monoraphidium neglectum SAG 48.87",
 "Ostreococcus_lucimarinus": "Ostreococcus lucimarinus", "Ostreococcus_tauri": "Ostreococcus tauri",
 "Picochlorum_renovo": "Picochlorum renovo", "Picochlorum_soloecismus_DOE101": "Picochlorum soloecismus DOE101",
 "Porphyra_umbilicalis": "Porphyra umbilicalis", "Pycnococcus_provasolii": "Pycnococcus provasolii",
 "Scenedesmus_obliquus_UTEX-393": "Scenedesmus obliquus UTEX-393", "Scenedesmus_sp._NREL-46B-D3": "Scenedesmus sp. NREL-46B-D3",
 "Synechococcus_moorigangaii": "Synechococcus moorigangaii", "Synechocystis_sp_PCC_6803": "Synechocystis sp. PCC 6803",
 "Trebouxia_sp._A1-2": "Trebouxia sp. A1-2", "Ulva_mutabilis": "Ulva mutabilis Føyn",
 "Arabidopsis_thaliana": "Arabidopsis thaliana", "Chlorella_sp._NC64A": "Chlorella sp. NC64A",
 "CP_MEM25": "Chlorella sp. MEM25", "Oryza_sativa": "Oryza sativa",
 "Chloropicon_primus": "Chloropicon primus CCMP1205", "Picochlorum_SE3": "Picochlorum sp. SE3"}

s4 = pd.read_excel(XL, "S4", header=1)
s4["Species"] = s4["Species"].map(ws)
s4 = s4.set_index("Species")
auth = pd.read_csv(f"{FIG3}/surSigExp-all.txt", sep="\t", index_col=0)
grp = pd.read_csv(f"{FIG3}/species_group.txt", sep="\t")
# species_group.txt uses R make.names()-style names ('-' and '/' -> '.'); map back by normalising
normk = lambda x: x.replace("-", ".").replace("/", ".")
grpmap = dict(zip(grp["sample"], grp["group"]))

rows = []
for col in auth.columns:
    s4n = ws(col2s4[col]); r = s4.loc[s4n]
    hab = str(r["Habitat"]).strip(); phy = str(r["Phylum"]).strip()
    s4lab = "salt" if hab.lower().startswith("salt") else "fresh"   # 'Parasitism' (Helicosporidium) -> fresh (see DECISIONS)
    g = grpmap.get(normk(col), "NA (absent)")
    rows.append(dict(matrix_column=col, s4_name=s4n, phylum=phy, s4_habitat_raw=hab, s4_label=s4lab,
                     species_group_label=g, matrix_species_row=int(auth.loc["species", col])))
md = pd.DataFrame(rows)
md["is_chlorophyta"] = md.phylum.eq("Chlorophyta")
md["label_used"] = np.where(md.is_chlorophyta, md.s4_label, "outgroup")
md["y_salt"] = np.where(md.is_chlorophyta, (md.s4_label == "salt").astype(int), -1)
md["s4_vs_matrixrow_agree"] = (md.s4_label.eq("salt").astype(int) == md.matrix_species_row)
gl = md.species_group_label.map({"sea_water": "salt", "fresh_water": "fresh", "outgroup": "outgroup"})
md["s4_vs_speciesgroup_agree"] = np.where(md.is_chlorophyta, gl.eq(md.s4_label), gl.eq("outgroup"))
md.to_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t", index=False)
dis = md[~md.s4_vs_matrixrow_agree | ~md.s4_vs_speciesgroup_agree]
dis.to_csv(f"{P}/results/label_concordance.tsv", sep="\t", index=False)
print(md.groupby(["phylum", "label_used"]).size().to_string())
print("\nChlorophyta salt/fresh:", md[md.is_chlorophyta].s4_label.value_counts().to_dict())
print("\nDiscordant entries:\n", dis[["matrix_column","phylum","s4_habitat_raw","species_group_label","matrix_species_row"]].to_string())

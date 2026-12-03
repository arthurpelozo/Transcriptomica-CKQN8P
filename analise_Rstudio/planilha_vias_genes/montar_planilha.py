"""Monta a planilha de consulta vias × genes do projeto CKQN8P.

Lê as tabelas exportadas por exportar_vias_genes.R (planilha_vias_genes/tmp)
e gera planilha_vias_genes/CKQN8P_vias_e_genes.xlsx com quatro abas:
Leia-me, Vias, Vias_x_genes e Genes. Só reorganiza e formata; nenhum
valor é recalculado. Usa apenas a biblioteca padrão e o openpyxl.

Execução (a partir de analise_Rstudio/):
    python -I planilha_vias_genes/montar_planilha.py planilha_vias_genes
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from openpyxl import Workbook
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

BASE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("planilha_vias_genes")
TMP = BASE / "tmp"
OUT = BASE / "CKQN8P_vias_e_genes.xlsx"

MODULOS = {
    "ECM_adhesion_cytoskeleton": "Matriz extracelular / adesão / citoesqueleto",
    "muscle_contractile": "Programa contrátil",
    "TGF_hypoxia_angiogenesis": "TGF / hipóxia / angiogênese",
    "immune_inflammatory": "Imune / inflamatório",
    "growth_metabolism_MYC": "MYC / crescimento / metabolismo",
    "translation_RNA_ribosome": "RNA / tradução / ribossomo",
    "mitochondrial_respiration": "Respiração mitocondrial",
    "cell_cycle_DNA_damage": "Ciclo celular / dano no DNA",
    "proteostasis_autophagy": "Proteostase / autofagia",
    "other": "Outros",
}
CONTEXTO = {
    "DOX_interaction_supported": "Interação com a DOX (C5)",
    "baseline_difference_plus_DOX_interaction": "Diferença basal (C2) + interação (C5)",
    "persistent_background_difference_without_pathway_C5": "Diferença basal persistente (C2), sem C5",
    "C3_difference_without_C2_or_C5_pathway_support": "Só C3, sem suporte de C2 ou C5",
}
COLECAO = {"Hallmark": "Hallmark", "Reactome": "Reactome", "KEGG_MEDICUS": "KEGG MEDICUS"}
ACRONIMOS = ["ECM", "MYC", "E2F", "rRNA", "tRNA", "mRNA", "DNA", "RNA", "UV", "mTORC1", "FAK",
             "CDC42", "RAC", "RHOA", "RHOG", "RHOGEF", "RHOGAP", "TGF", "IL2", "STAT5", "KRAS",
             "TNF", "NFKB", "TCA", "ATP", "OXPHOS", "G2M", "P53", "PI3K", "AKT", "MTOR", "WNT",
             "NOTCH", "JAK", "STAT3", "IL6", "NMD", "SUMO", "GTPase"]


def nome_legivel(pid):
    x = re.sub(r"^(HALLMARK|REACTOME|KEGG_MEDICUS_REFERENCE|KEGG_MEDICUS_VARIANT|KEGG_MEDICUS)_", "", pid)
    x = x.replace("_", " ").lower().capitalize()
    for a in ACRONIMOS:
        x = re.sub(rf"\b{re.escape(a.lower())}\b", a, x, flags=re.IGNORECASE)
    x = re.sub(r"\bitga b\b", "ITGA/B", x, flags=re.IGNORECASE)
    x = re.sub(r"\bcomplex i\b", "Complex I", x, flags=re.IGNORECASE)
    return x


def ler(nome):
    with open(TMP / nome, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(v):
    if v in ("", "NA", None):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def tf(v):
    return str(v).upper() == "TRUE"


def sim_nao(b):
    return "Sim" if b else "Não"


def direcao(v, pos="Maior em shBclaf1·DOX", neg="Menor em shBclaf1·DOX"):
    return "" if v is None else (pos if v > 0 else neg)


def fdr_key(v):
    return 2.0 if v is None else v


# ---------------------------------------------------------------- leitura
vias = ler("vias.tsv")
memb = ler("membros.tsv")
genes = ler("genes.tsv")
assert len(vias) == 1059 and sum(tf(v["robusta_C3"]) for v in vias) == 125 and len(genes) == 12232

for v in vias:
    v["Via"] = nome_legivel(v["pathway"])
    v["rob"] = tf(v["robusta_C3"])
    for k in ("NES_C1", "FDR_C1", "NES_C2", "FDR_C2", "NES_C3", "FDR_C3", "NES_C4", "FDR_C4", "NES_C5",
              "FDR_C5", "ssGSEA_delta_C3", "ssGSEA_FDR_C3", "ssGSEA_delta_C5", "ssGSEA_FDR_C5"):
        v[k] = num(v[k])
vias.sort(key=lambda v: (not v["rob"], fdr_key(v["FDR_C3"])))
ordem = {v["pathway"]: i for i, v in enumerate(vias)}
via_por_id = {v["pathway"]: v for v in vias}

G = {}
for g in genes:
    for k in list(g):
        if k.startswith(("logFC_", "FDR_")) or k == "logCPM":
            g[k] = num(g[k])
    G[g["gene_id"]] = g

# ---------------------------------------------------------------- aba Vias
cab_vias = ["Via", "ID MSigDB", "Coleção", "Nº de genes testados", "Robusta no C3", "Direção no C3",
            "Módulo biológico", "Grupo não redundante", "Representante do grupo", "Contexto (C2/C5)",
            "NES C3", "FDR C3", "Δ ssGSEA C3", "FDR ssGSEA C3", "Genes leading edge C3",
            "NES C5", "FDR C5", "Δ ssGSEA C5", "FDR ssGSEA C5", "Genes leading edge C5",
            "NES C1", "FDR C1", "NES C4", "FDR C4", "NES C2", "FDR C2"]
linhas_vias = []
for v in vias:
    linhas_vias.append([
        v["Via"], v["pathway"], COLECAO.get(v["collection"], v["collection"]), int(v["n_genes"]),
        sim_nao(v["rob"]), direcao(v["NES_C3"]), MODULOS.get(v["primary_module"], ""),
        v["redundancy_cluster"], sim_nao(tf(v["representante"])) if v["rob"] else "",
        CONTEXTO.get(v["context_class"], ""),
        v["NES_C3"], v["FDR_C3"], v["ssGSEA_delta_C3"], v["ssGSEA_FDR_C3"], int(v["n_LE_C3"]),
        v["NES_C5"], v["FDR_C5"], v["ssGSEA_delta_C5"], v["ssGSEA_FDR_C5"], int(v["n_LE_C5"]),
        v["NES_C1"], v["FDR_C1"], v["NES_C4"], v["FDR_C4"], v["NES_C2"], v["FDR_C2"]])

# ---------------------------------------------------------------- aba Vias × genes
cab_vg = ["Via", "Coleção", "Via robusta no C3", "Módulo biológico", "NES da via (C3)", "FDR da via (C3)",
          "Gene", "Ensembl ID", "Leading edge C3", "Leading edge C5", "log2FC C3", "FDR C3",
          "Gene significativo C3", "Direção do gene C3", "log2FC C5", "FDR C5", "log2FC C1", "FDR C1",
          "log2FC C4", "FDR C4", "log2FC C2", "FDR C2", "logCPM médio"]
memb.sort(key=lambda r: (ordem[r["pathway"]], not tf(r["LE_C3"]), fdr_key(G[r["gene_id"]]["FDR_C3"])))
linhas_vg = []
n_vias = defaultdict(int)
n_rob = defaultdict(int)
le_rob = defaultdict(list)
for r in memb:
    v, g = via_por_id[r["pathway"]], G[r["gene_id"]]
    le3 = tf(r["LE_C3"])
    n_vias[r["gene_id"]] += 1
    if v["rob"]:
        n_rob[r["gene_id"]] += 1
        if le3:
            le_rob[r["gene_id"]].append(v["Via"])
    linhas_vg.append([
        v["Via"], COLECAO.get(v["collection"], v["collection"]), sim_nao(v["rob"]),
        MODULOS.get(v["primary_module"], ""), v["NES_C3"], v["FDR_C3"],
        g["gene_name"], r["gene_id"], sim_nao(le3), sim_nao(tf(r["LE_C5"])),
        g["logFC_C3"], g["FDR_C3"],
        sim_nao(g["FDR_C3"] is not None and g["FDR_C3"] < 0.05),
        direcao(g["logFC_C3"], "Maior", "Menor"),
        g["logFC_C5"], g["FDR_C5"], g["logFC_C1"], g["FDR_C1"], g["logFC_C4"], g["FDR_C4"],
        g["logFC_C2"], g["FDR_C2"], g["logCPM"]])

# ---------------------------------------------------------------- aba Genes
cab_g = ["Gene", "Ensembl ID", "logCPM médio", "log2FC C3", "FDR C3", "Direção C3", "log2FC C5", "FDR C5",
         "log2FC C1", "FDR C1", "log2FC C4", "FDR C4", "log2FC C2", "FDR C2", "Nº de vias testadas",
         "Nº de vias robustas (C3)", "Leading edge em nº de vias robustas",
         "Vias robustas em que é leading edge (C3)"]
linhas_g = []
for g in sorted(genes, key=lambda g: fdr_key(g["FDR_C3"])):
    gid = g["gene_id"]
    linhas_g.append([
        g["gene_name"], gid, g["logCPM"], g["logFC_C3"], g["FDR_C3"], direcao(g["logFC_C3"], "Maior", "Menor"),
        g["logFC_C5"], g["FDR_C5"], g["logFC_C1"], g["FDR_C1"], g["logFC_C4"], g["FDR_C4"],
        g["logFC_C2"], g["FDR_C2"], n_vias[gid], n_rob[gid], len(le_rob[gid]),
        "; ".join(le_rob[gid])[:32000]])

# ---------------------------------------------------------------- escrita
FONTE = "Arial"
wb = Workbook()
wb._named_styles["Normal"].font = Font(name=FONTE, size=10)
H_FONT = Font(name=FONTE, size=10, bold=True, color="FFFFFF")
H_FILL = PatternFill("solid", fgColor="1F3A5F")


def formato(col):
    if "FDR" in col:
        return "0.00E+00"
    if "NES" in col or "log2FC" in col or "logCPM" in col:
        return "0.00"
    if "Δ" in col:
        return "0.000"
    return None


def escrever(ws, cab, linhas, larguras, escala):
    ws.append(cab)
    for row in linhas:
        ws.append(row)
    n = ws.max_row
    for j, col in enumerate(cab, start=1):
        c = ws.cell(row=1, column=j)
        c.font, c.fill = H_FONT, H_FILL
        c.alignment = Alignment(wrap_text=True, vertical="center")
        letra = get_column_letter(j)
        ws.column_dimensions[letra].width = larguras.get(col, 13)
        f = formato(col)
        if f:
            for (cell,) in ws.iter_rows(min_row=2, max_row=n, min_col=j, max_col=j):
                cell.number_format = f
        if col in escala:
            ws.conditional_formatting.add(
                f"{letra}2:{letra}{n}",
                ColorScaleRule(start_type="num", start_value=-3, start_color="2A78D6",
                               mid_type="num", mid_value=0, mid_color="FFFFFF",
                               end_type="num", end_value=3, end_color="E34948"))
    ws.row_dimensions[1].height = 42
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(cab))}{n}"


ws = wb.active
ws.title = "Leia-me"
texto = [
    ("CKQN8P · Vias biológicas e genes (consulta)", "titulo"),
    ("Transcriptoma de cardiomioblastos H9c2 com shRNA controle (shCT) ou contra Bclaf1 (shBclaf1), sem (CT) ou com doxorrubicina (DOX); 16 amostras de RNA-seq 3′.", ""),
    ("", ""),
    ("Contrastes", "sub"),
    ("C1 = shCT·DOX − shCT·CT (efeito da DOX nas células controle)", ""),
    ("C2 = shBclaf1·CT − shCT·CT (diferença entre constructos sem DOX)", ""),
    ("C3 = shBclaf1·DOX − shCT·DOX (diferença entre constructos sob DOX; comparação principal)", ""),
    ("C4 = shBclaf1·DOX − shBclaf1·CT (efeito da DOX nas células com Bclaf1 reduzida)", ""),
    ("C5 = C4 − C1 = C3 − C2 (interação: a resposta à DOX difere entre os constructos)", ""),
    ("", ""),
    ("Abas", "sub"),
    (f"Vias: as {len(linhas_vias)} vias testadas (Hallmark 49, Reactome 898, KEGG MEDICUS 112), com GSEA nos 5 contrastes e ssGSEA em C3 e C5. As 125 vias robustas no C3 aparecem primeiro, ordenadas pelo FDR.", ""),
    (f"Vias_x_genes: uma linha por par via–gene ({len(linhas_vg):,} linhas).".replace(",", ".") + " Filtre a coluna Via para ver todos os genes de uma via; os genes de leading edge no C3 aparecem primeiro.", ""),
    (f"Genes: os {len(linhas_g):,} genes testados".replace(",", ".") + ", com edgeR nos 5 contrastes e em quantas vias robustas cada gene aparece e é leading edge.", ""),
    ("", ""),
    ("Como ler", "sub"),
    ("NES (GSEA): positivo = genes da via concentrados entre os maiores no primeiro grupo do contraste (no C3, maiores em shBclaf1·DOX); negativo = entre os menores.", ""),
    ("FDR: taxa de descobertas falsas de Benjamini–Hochberg. Significativo quando FDR < 0,05.", ""),
    ("Δ ssGSEA: diferença média do escore por amostra entre os grupos do contraste, testada com limma.", ""),
    ("Via robusta no C3: FDR < 0,05 no GSEA e no ssGSEA, com a mesma direção.", ""),
    ("Leading edge: genes da via que carregam o sinal do enriquecimento no GSEA (aparecem antes do pico do escore). São os genes mais relevantes de cada via naquele contraste.", ""),
    ("log2FC: +1 = o dobro; −1 = a metade. Cores: azul = menor, vermelho = maior (escala de −3 a +3).", ""),
    ("Módulo biológico, grupo não redundante e contexto (C2/C5) foram definidos na síntese final (etapa 10) apenas para as 125 vias robustas.", ""),
    ("", ""),
    ("Sugestão de uso", "sub"),
    ("1) Na aba Vias, filtre Robusta no C3 = Sim. 2) Copie o nome de uma via e filtre a aba Vias_x_genes por ela. 3) Veja quais genes são leading edge e significativos (FDR C3 < 0,05) e o tamanho do efeito (log2FC). 4) Na aba Genes, veja em quantas vias robustas um gene aparece.", ""),
    ("", ""),
    ("Cautela", "sub"),
    ("O constructo shCT coincide com a contaminação por Mycoplasma hyorhinis (amostras 1–8). C2 e C3 comparam contextos experimentais completos, não o efeito isolado de Bclaf1. O gene-alvo é ENSRNOG00000058050 (anotado como Mtfr2 no Ensembl 114).", ""),
    ("", ""),
    ("Origem dos dados", "sub"),
    ("edgeR 4.8 (step3_edgeR), fgsea 1.36 (step6_Hallmark_GSEA, step8_Reactome_KEGG), GSVA/limma (step9_pathway_activity), síntese (step10_final_synthesis). Coleções MSigDB 2025.1.Hs convertidas para rato (msigdbr). Gerada por planilha_vias_genes/exportar_vias_genes.R e montar_planilha.py; nenhum valor foi recalculado.", ""),
]
for i, (txt, tipo) in enumerate(texto, start=1):
    c = ws.cell(row=i, column=1, value=txt)
    if tipo == "titulo":
        c.font = Font(name=FONTE, size=14, bold=True, color="1F3A5F")
    elif tipo == "sub":
        c.font = Font(name=FONTE, size=11, bold=True, color="1F3A5F")
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 140

escrever(wb.create_sheet("Vias"), cab_vias, linhas_vias,
         {"Via": 52, "ID MSigDB": 40, "Coleção": 14, "Módulo biológico": 34, "Contexto (C2/C5)": 34,
          "Direção no C3": 22, "Grupo não redundante": 14},
         ["NES C3", "NES C5", "NES C1", "NES C4", "NES C2"])
escrever(wb.create_sheet("Vias_x_genes"), cab_vg, linhas_vg,
         {"Via": 52, "Módulo biológico": 30, "Gene": 14, "Ensembl ID": 22},
         ["log2FC C3", "log2FC C5"])
escrever(wb.create_sheet("Genes"), cab_g, linhas_g,
         {"Gene": 14, "Ensembl ID": 22, "Vias robustas em que é leading edge (C3)": 90},
         ["log2FC C3", "log2FC C5", "log2FC C1", "log2FC C4", "log2FC C2"])

wb.save(OUT)
print(f"ok: {OUT}  vias={len(linhas_vias)}  pares={len(linhas_vg)}  genes={len(linhas_g)}")

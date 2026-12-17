"""Rule-based mapping of CELLxGENE cell_type labels to coarse classes per tissue (first matching rule wins)."""
import re
RULES = {
 "brain": [
  ("OPC", r"oligodendrocyte precursor"),
  ("oligodendrocyte", r"oligodendrocyte"),
  ("astrocyte", r"astrocyte|bergmann glial"),
  ("microglia_macrophage", r"microglia|macrophage"),
  ("vascular", r"endothelial|pericyte|mural|smooth muscle|leptomeningeal|fibroblast|perivascular|vascular"),
  ("inhibitory_neuron", r"gaba|interneuron|medium spiny|chandelier|ganglionic eminence"),
  ("excitatory_neuron", r"glutamatergic|pyramidal|granule cell|projecting|intratelencephalic"),
  ("neuron_unspecified", r"neuron|neural cell"),
 ],
 "lung": [
  ("macrophage", r"macrophage"),
  ("monocyte_DC", r"monocyte|dendritic"),
  ("T_NK", r"t cell|natural killer|thymocyte|nk cell|innate lymphoid"),
  ("B_plasma", r"b cell|plasma"),
  ("alveolar_epithelial", r"alveolar type|pneumocyte"),
  ("airway_epithelial", r"club|ciliated|basal|secretory|goblet|epithelial|ionocyte|serous|mucous|brush"),
  ("endothelial", r"endothelial"),
  ("stromal", r"fibroblast|pericyte|smooth muscle|adventitial|stromal|mesothel|myofibroblast|mesenchymal"),
  ("granulocyte_mast", r"mast|neutrophil|basophil|eosinophil|granulocyte"),
 ],
 "blood": [
  ("exclude_platelet_ery", r"platelet|erythro|megakaryocyte|reticulocyte"),
  ("HSPC", r"hematopoietic|progenitor|stem cell"),
  ("CD4_T", r"cd4-positive|regulatory t cell|t-helper|helper t"),
  ("CD8_T", r"cd8-positive|cytotoxic t"),
  ("other_T", r"t cell|thymocyte|mucosal invariant|gamma-delta"),
  ("NK", r"natural killer|nk cell|innate lymphoid"),
  ("B_plasma", r"b cell|plasma|plasmablast"),
  ("classical_monocyte", r"classical monocyte|cd14-positive monocyte|cd14-positive, cd16-negative"),
  ("nonclassical_monocyte", r"non-classical monocyte|intermediate monocyte|cd16-positive monocyte|cd14-low"),
  ("monocyte_other", r"monocyte|macrophage"),
  ("DC", r"dendritic"),
  ("granulocyte", r"neutrophil|basophil|eosinophil|granulocyte|mast"),
 ],
}
def coarse(cell_type: str, tissue: str) -> str:
    s = str(cell_type).lower()
    if tissue == "blood" and re.search(r"non-classical monocyte|intermediate monocyte", s):
        return "nonclassical_monocyte"
    for name, pat in RULES[tissue]:
        if re.search(pat, s): return name
    return "other"

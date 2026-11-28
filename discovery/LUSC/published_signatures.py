"""Published prognostic signatures used as gold-standard comparators in the LUSC benchmark.

Every list below was verified against the PRIMARY source (or its PMC full text) before being
entered here -- none is reconstructed from memory. Provenance is recorded per signature.

  Zhu-15      Zhu CQ et al., J Clin Oncol 2010;28(29):4417-24. PMID 20823422. The JBR.10
              15-gene NSCLC prognostic/predictive signature. Genes read from Table 2 of the
              PMC full text (PMC2988634); cross-checked against the UHN patent CA2839846A1.
  Boutros-6   Boutros PC et al., PNAS 2009;106(8):2824-8. PMID 19196983 (PMC2636731). The 6
              genes are named verbatim in the paper body.
  Chen-5      Chen HY et al., N Engl J Med 2007;356(1):11-20. PMID 17202451.
  Lau-3       Lau SK et al., J Clin Oncol 2007;25(35):5562-9. PMID 18065728.
  MKI67-only  single-gene proliferation control (not a published panel) -- the floor that any
              multi-gene signature should beat.

DELIBERATELY ABSENT -- Raponi-50 (Raponi M et al., Cancer Res 2006;66(15):7466-72, PMID
16885343), the only squamous-NATIVE signature of this era. Its 50 probe sets are published
only in closed-access Supplementary Table S4 and could not be retrieved; no secondary source
reproduces the list. It is omitted rather than guessed. CONSEQUENCE: every comparator here was
derived on mixed or adenocarcinoma-weighted NSCLC cohorts, so this benchmark has NO
squamous-native published comparator. Say so wherever these numbers are reported.

CORRELATION CAVEAT -- Lau-3 and Boutros-6 come from the same group and discovery dataset and
share STX1A + HIF1A. They are not independent comparators.
"""

GOLD = {
    "Zhu-15":     ["ATP1B1", "TRIM14", "FAM64A", "FOSL2", "HEXIM1", "MB", "L1CAM", "UMPS",
                   "EDN3", "STMN2", "MYT1L", "IKBKAP", "MLANA", "MDM2", "ZNF236"],
    "Boutros-6":  ["STX1A", "HIF1A", "CCT3", "HLA-DPB1", "MAFK", "RNF5"],
    "Chen-5":     ["DUSP6", "MMD", "STAT1", "ERBB3", "LCK"],
    "Lau-3":      ["STX1A", "HIF1A", "CCR7"],
    "MKI67-only": ["MKI67"],
}

# paper-era symbol -> modern HGNC alternates (and vice versa). The Xena HiSeqV2 universe uses
# 2015-era symbols, the GEO .annot tables are newer, so both directions are needed.
ALIAS = {
    "FAM64A": ["PIMREG"], "PIMREG": ["FAM64A"],
    "IKBKAP": ["ELP1"],   "ELP1":   ["IKBKAP"],
}

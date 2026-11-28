"""Published prognostic signatures used as gold-standard comparators in the COADREAD benchmark.

Every list below was verified against a primary or peer-reviewed source before being entered here
-- none is reconstructed from memory. Provenance and the exact known gaps are recorded per entry.
This matters more in colorectal than anywhere else in the project: the manuscript's colorectal
claim is that "the curated commercial signatures (Oncotype-colon, proliferation) DID validate, but
our data-driven panel did not transfer", so a wrong gene list would corrupt the one comparison
this arm exists to make.

  Oncotype-colon-7  Clark-Langone KM et al., BMC Cancer 2010;10:691 (PMC3016296), which states the
                    genes verbatim; same assay as O'Connell MJ et al., JCO 2010 (cite as ONE
                    signature, not two -- same assay, same four development studies).
                    ONLY THE 7 RECURRENCE GENES ARE USED. The assay's other 5 genes (ATP5E/ATP5F1E,
                    GPX1, PGK1, VDAC2, UBB) are RT-PCR *reference/normalisation* genes, not
                    prognostic features; this pipeline already rank-normalises within cohort, so
                    including them would add noise and misrepresent the assay. The source paper
                    prints "MK167", a known typo for MKI67.
  ColoPrint-17      Salazar R et al., JCO 2011 (18 features). 17 of 18 recovered, agreeing exactly
                    across two independent sources: Sanz-Pamplona et al., PLOS ONE 2012;7:e48877
                    File S4 column SL10, and Demirkol Canli, Acta Medica 2022;53:133-143 Tables
                    1-2 (which also give the HG-U133Plus2 probesets).
                    THE 18th FEATURE IS NOT RECOVERED and is NOT guessed: ColoPrint is probe-based
                    (Agilent 44K custom), and the 18th probe is an unannotated EST with no official
                    symbol. Both sources yield only 17 symbols.
  ColDx-537         Kennedy RD et al., JCO 2011;29:4620-6. The published assay is 634 PROBE SETS on
                    the Almac Colorectal Cancer DSA (custom Affymetrix, 61,528 probe sets), NOT a
                    gene list -- the mapping is not 1:1. What is entered here is the 537 official
                    gene symbols those probe sets map to (Sanz-Pamplona File S4, column KN11).
                    ~97 probe sets had no unique symbol and 3 targets are ANTISENSE transcripts
                    (MUC3A, OLFM4, RNF39) that a symbol list cannot represent. So this is an
                    APPROXIMATION of the published assay -- say so in any methods text. The
                    authoritative probe list is Table 6 of patent US10196691B2, a scanned image;
                    OCR was deliberately not attempted to avoid symbol corruption.
  MKI67-only        single-gene proliferation floor; the "proliferation" comparator the manuscript
                    names. Note it is also one of the 7 Oncotype recurrence genes.

INDEPENDENCE: the three commercial signatures are mutually independent in group, platform and
discovery cohort (Genomic Health/NSABP RT-PCR; Agendia/Barcelona-Amsterdam Agilent; Almac/Belfast
custom Affymetrix FFPE). Gene-level overlap is essentially nil -- Oncotype n ColoPrint = 0,
Oncotype n ColDx = 0, ColoPrint n ColDx = {CYFIP2, PPARA}.
"""

GOLD = {
    "Oncotype-colon-7": ["BGN", "FAP", "INHBA", "MKI67", "MYBL2", "MYC", "GADD45B"],
    "ColoPrint-17": [
        "CTSC", "CYFIP2", "EDEM1", "HSD3B1", "IL2RA", "IL2RB", "LAMA3", "LIF", "MCTP1", "PIM3", "PLIN3",
        "PPARA", "PYROXD1", "SLC6A11", "THNSL2", "ZBED4", "ZNF697"
    ],
    "MKI67-only": ["MKI67"],
    "ColDx-537": [
        "ABR", "ACTN4", "ADAM28", "ADIPOR2", "AES", "ANGPTL6", "ANKS4B", "ANP32A", "ANXA4", "APBB2",
        "APOE", "APOL1", "APOL2", "APOL6", "ARCN1", "ARHGAP12", "ARHGAP26", "ARHGAP4", "ARHGAP8",
        "ARHGEF1", "ARHGEF2", "ARL17A", "ARL17B", "ARRB2", "ARRDC3", "ARSD", "ARSE", "ASPH", "ATL2",
        "ATP2B4", "ATP2C2", "ATP5G1", "ATP6V0A1", "AXIN2", "B3GNT3", "B4GALT5", "BBS4", "BCL9L",
        "BICD1", "BIRC6", "BLCAP", "BMP2", "BMPR1A", "BTBD3", "BUB3", "C11orf2", "C11orf35", "C12orf47",
        "C15orf42", "C17orf63", "C17orf76-AS1", "C1orf21", "C1orf27", "C2orf89", "C6orf203", "C8orf38",
        "C9orf3", "C9orf7", "CALM3", "CAMK1D", "CAPN12", "CAPS", "CCDC90A", "CCND2", "CD177", "CD200",
        "CD93", "CDC42BPG", "CDC42SE2", "CDHR1", "CDK11A", "CDK11B", "CDK12", "CDS2", "CEACAM5",
        "CEACAM6", "CEP120", "CEP152", "CFB", "CFTR", "CHAF1A", "CHD2", "CHD3", "CHID1", "CLCF1",
        "CLCN2", "CLDN2", "CLPTM1L", "COL12A1", "COMMD10", "CORO1C", "CPEB2", "CPNE7", "CREBL2",
        "CSNK1A1", "CTBP2", "CTGF", "CTSD", "CUL9", "CXCL9", "CYFIP2", "CYP1B1", "CYP3A5", "DBT",
        "DCLRE1C", "DDX17", "DDX27", "DDX39B", "DECR1", "DEDD", "DGAT1", "DHRS11", "DHX34", "DLG3",
        "DLG5", "DNAH2", "DNAJC10", "DNAJC16", "DOK3", "DOT1L", "DSP", "DUOXA2", "DYNC1H1", "ECE1",
        "EEA1", "EEF2K", "EFNA3", "EFR3A", "EGFR", "EHBP1L1", "EIF2C2", "EIF2S2", "EIF3K", "EIF4G3",
        "ELOVL5", "EME2", "EML2", "EPHB4", "ERF", "ETNK1", "EVPL", "EWSR1", "FA2H", "FAM118B",
        "FAM184B", "FAM190A", "FAM215A", "FAM60A", "FAM83G", "FANCD2", "FAT1", "FBXO45", "FCGBP",
        "FGFBP1", "FKBP10", "FKBP8", "FLCN", "FLNB", "FLT1", "FNDC3B", "FNIP1", "FOXO3", "FOXP4",
        "FOXRED2", "FRAT2", "FRYL", "FZR1", "G3BP2", "GABARAP", "GALNT4", "GALNT5", "GBP1", "GCC2",
        "GFPT1", "GGCX", "GLB1", "GLUL", "GMDS", "GNL1", "GOLGA2", "GOSR1", "GPRC5A", "GPT2", "GRB7",
        "GREM1", "GRHL2", "GRIN2D", "GSTO2", "GTF2F1", "GTSE1", "GUF1", "HCN3", "HCP5", "HELZ", "HIF1A",
        "HIP1R", "HIST1H2AJ", "HIST1H4J", "HIST1H4K", "HIST2H2AA4", "HKR1", "HMGB1", "HMGB3",
        "HNF1A-AS1", "HNRNPL", "HOXB3", "HOXB8", "HSCB", "HSPD1", "ICAM1", "ID2", "IFIT3", "IGF1",
        "IGF2", "IGF2R", "IGFBP2", "IGKJ3", "IGKJ4", "IGLL5", "IGLV2-14", "IL17RC", "IL32", "INO80",
        "INPP4B", "INSR", "IQSEC1", "IREB2", "IRF6", "ITGA6", "JUN", "KANK1", "KCNE3", "KCNK1",
        "KDELR3", "KIAA0141", "KIAA0319L", "KIAA1217", "KIF21A", "KIF24", "KIFC2", "KLF6", "KLRC1",
        "KLRC2", "KRT17", "KRT18", "LARP1", "LARP4B", "LCN12", "LCP1", "LILRB2", "LIMK2", "LMTK2",
        "LRCH1", "LRRC1", "LRRC37A", "LRRC37A2", "LRRC37B", "LRRC37BP1", "LRRC59", "LRRFIP2", "LYPLA1",
        "MACC1", "MACF1", "MACROD1", "MAPK1IP1L", "MARS", "MAST2", "MAVS", "MED1", "MED12", "MED28",
        "MEF2A", "MEX3A", "MGEA5", "MICA", "MIR612", "MLPH", "MMP1", "MMP25", "MORC3", "MRPL23",
        "MRPL52", "MRPS10", "MSX1", "MTA2", "MUC2", "MUC3A", "MUC6", "MUM1", "MYO10", "MYO1E", "NAA50",
        "NBN", "NCAPD2", "NCOR1", "NDRG2", "NDUFA13", "NET1", "NFIX", "NHLRC3", "NMD3", "NOL8",
        "NOTCH2", "NOTCH2NL", "NPIPL2", "NPIPL3", "NR3C2", "NR6A1", "NRN1", "NSRP1", "NT5E", "NUMB",
        "NUP50", "OAF", "OLFM4", "OS9", "OSBP", "OXSR1", "P2RY2", "P4HB", "PABPN1", "PAG1", "PARP14",
        "PARP6", "PCLO", "PDPN", "PEA15", "PER1", "PEX5", "PHF21A", "PHF3", "PHLDA1", "PICK1", "PIGR",
        "PKM2", "PLBD2", "PLEKHG3", "PLK4", "PLXNA3", "PLXNB2", "PML", "PNMA2", "POLR2A", "POLR2F",
        "POLR3A", "POSTN", "PPARA", "PPDPF", "PPFIBP1", "PPIF", "PPP1R14C", "PPP1R21", "PPP2R2D",
        "PPP3CA", "PPP6R2", "PPPDE2", "PRKAR2A", "PRKDC", "PRPF40A", "PRPF8", "PTBP3", "PTK2", "PTP4A1",
        "PVR", "QPRT", "RAB11A", "RABGAP1", "RABIF", "RALBP1", "RAPH1", "RASA1", "RBBP4", "RBM19",
        "RBM47", "RBM4B", "RCL1", "RERE", "RGPD3", "RGPD4", "RGPD5", "RHBDD1", "RHOJ", "RHOQ", "RHOV",
        "RMND5A", "RNF123", "RNF145", "RNF213", "RNF39", "RNF43", "RNF44", "ROBO1", "RPL32P3", "RSRC1",
        "RTEL1", "RUNX1", "SAMD4B", "SATB2", "SCD", "SCRN2", "SDC4", "SEPP1", "SERPINE1", "SESN2",
        "SETMAR", "SH3D19", "SH3GLB1", "SIGMAR1", "SIK3", "SIPA1L3", "SLA", "SLC11A2", "SLC20A2",
        "SLC26A6", "SLC2A14", "SLC2A3", "SLC30A7", "SLC35G4", "SLC37A1", "SLC39A14", "SLC39A7",
        "SLC6A6", "SLCO4A1", "SLK", "SMARCA4", "SMARCC1", "SMARCD1", "SMC4", "SMC5", "SMTN", "SMURF1",
        "SMURF2", "SNAPC3", "SND1", "SNHG12", "SNORD84", "SNRPN", "SNTB2", "SNURF", "SOD2", "SORD",
        "SP100", "SPDYE2", "SRGAP1", "SSFA2", "SSR1", "SSR3", "ST7L", "STAT1", "SULT1C2", "SULT2B1",
        "SVIL", "SZT2", "TAF15", "TAOK2", "TAPBP", "TAX1BP1", "TBK1", "TBL1XR1", "TCEAL4", "TCEB3",
        "TCF7L2", "TCOF1", "TEAD3", "TEX10", "TFAM", "TFRC", "THBD", "THRA", "TIA1", "TICAM2", "TIMM22",
        "TJP2", "TLCD2", "TMED7", "TMED7-TICAM2", "TMEM184A", "TMEM53", "TMEM87A", "TMEM97", "TMPRSS4",
        "TNFAIP8", "TNFRSF10A", "TNFRSF6B", "TNIK", "TNPO1", "TNPO3", "TNS1", "TOM1L2", "TPBG",
        "TRAPPC11", "TRAPPC6A", "TRIM2", "TRIM31", "TRIM5", "TRIO", "TRPS1", "TSKU", "TSPAN1", "TSR2",
        "TTC39B", "TTYH3", "TYRO3", "UBTD1", "UHRF1", "USP12", "USP32", "VDR", "VEGFA", "VPS26B",
        "VPS53", "WBP11", "WDR45", "WHSC1", "WHSC1L1", "WSB1", "WWC2", "XPC", "YIPF2", "YJEFN3",
        "YLPM1", "YPEL5", "ZC3HAV1", "ZFAND3", "ZHX2", "ZMYND8", "ZNF175", "ZNF418", "ZNF592", "ZNF609",
        "ZNF655", "ZNF69", "ZNF75A", "ZNF770", "ZNF814", "ZNRF3", "ZXDC"
    ],
}

# paper-era symbol -> modern HGNC alternates (and vice versa). The Xena HiSeqV2 universe uses
# 2015-era symbols while the GEO GPL570 .annot table is newer, so both directions are needed.
ALIAS = {
    "PLIN3": ["M6PRBP1", "TIP47"], "M6PRBP1": ["PLIN3"], "TIP47": ["PLIN3"],
    "PYROXD1": ["C12orf31"], "C12orf31": ["PYROXD1"],
    "THNSL2": ["C2orf37"], "C2orf37": ["THNSL2"],
    "AES": ["TLE5"], "TLE5": ["AES"],
    "ATP5E": ["ATP5F1E"], "ATP5F1E": ["ATP5E"],
}

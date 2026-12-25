# Gene sets for study analyses

Stage these inputs under `RBD_DATA_DIR/gene_sets/` for full mode. The repository provides synthetic examples separately.

- `locked_signatures.csv` — the 4,992-row frozen programme signature table
  (md5 8a5a60cfab807e9bb49642dfeb7f399c in the archived analysis record),
  9 signatures: PD_molecular_state, TNF_NFkB_inflammatory, IFN_gamma,
  IFN_alpha, innate_myeloid, antigen_presentation, RHO_RAC_GTPase,
  cytoskeleton, activated_monocyte_identity.
- `msigdb_hallmark_reactome.gmt(.gz)` — MSigDB Hallmark + Reactome gene sets
  used by `src/03_pathway/run_fgsea.R`.

  MSigDB redistribution terms restrict re-distribution of the GMT files, so
  they are not included; retrieve them from the MSigDB release archive:

      https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt
        md5 d3606c325b9862bf3ea7991c2c2bf7d7
        sha256 ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772
      https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c2.cp.reactome.v2024.1.Hs.symbols.gmt
        md5 dccd81fc2421f7ad64a123409c94a565
        sha256 9ea1b5e656597daf423e41c5ebcaa9892bfedf3292fff768605d7b0d5e5e9703

  The original analysis built its Hallmark
  sets from the 2024.1.Hs Hallmark GMT (confirmed from the execution trace)
  but its Reactome sets (1,839 sets, pre-2023 Reactome names such as
  REACTOME_ARACHIDONATE_METABOLISM) do not correspond to the 2024.1.Hs
  Reactome GMT (1,736 sets) or to msigdbr 24.1.0 / 26.1.1; the Reactome
  source release is unresolved. Re-executing with the 2024.1.Hs GMTs gives
  biologically concordant results (NES Spearman rho 0.990, median |delta NES|
  0.012, leading-edge Jaccard median 1.0; manuscript anchors reproduce), but
  1,393 sets pass the size filter vs 1,488 archived, so exact numerical
  reproduction of the Reactome rows is not possible. The archived
  `q1_paper/03_pathway/fgsea_*.csv` tables remain the results of record.
  See `verification/verify_fgsea_rerun_2024_1.R` and the verification manifest.

Place the original `locked_signatures.csv` under `data/original/gene_sets/`
(the demo mode uses its own synthetic signatures and never reads this
directory).

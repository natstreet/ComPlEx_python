# validate_complex — Python vs R concordance (run 2026-10-22)

Subset: 1,500 genes/species, SEED=42; inputs spruce SC_expression.txt vs pine
PC_expression.txt, orthologs doc/genes_ortholog_categories.tsv (genes without an
orthogroup excluded; 3% density). 1,053 ortholog pairs among the sampled genes.
Reproduce (`<deposit>` as in `validation/VALIDATION_NOTE.md`):

    export N_GENES=1500 SEED=42 \
      S1_EXPR=<deposit>/data/expression/SC_expression.txt \
      S2_EXPR=<deposit>/data/expression/PC_expression.txt \
      ORTHO_FILE=<deposit>/doc/genes_ortholog_categories.tsv
    python3 validate_complex.py && Rscript validate_complex.R && python3 validate_complex.py

Optimised (float32 vectorised) vs float64 loop reference:
  x1/x2 exact match 1.0000; m1/m2 1.0000; median rel p-error 0.00e+00
  FDR<0.05: opt 191 / ref 191 / intersection 191 (0 only-opt, 0 only-ref)

Python vs R (original ComPlEx algorithm):
  candidate pairs (overlap > 0 in both directions): py 516 / r 516 (0 differ)
  co-expressolog CALLS: py 191 / r 191 / intersection 191 (0 discordant)
  per-gene degree Spearman rho = 1.000 (both species)

Conclusion: identical co-expressolog calls on this subset.

# Lasso peptides: biology and biosynthetic machinery
- Lasso peptides are RiPPs.
- They are encoded with dedicated maturation machinery.
- Key enzymes include a protease and cyclase.
- The mature product is a threaded, lariat-like peptide.
---
Presenter notes: Start from biology, not the pipeline. The important concept is the cassette or BGC: a short precursor plus the machinery that matures it. The precursor contains leader and core regions; the protease removes the leader and the cyclase helps form the characteristic lasso topology.

# The precursor annotation problem
- Precursors are short.
- Mature products are heavily modified.
- Standard CDS annotation often misses them.
- The machinery is much easier to detect.
---
Presenter notes: This is the key computational asymmetry. The peptide we care about is small and easy to miss, while the associated machinery is larger and more conserved, so standard gene finders and BGC tools are much better at finding the factory than the final product.

# Anchor strategy: marked regions first
- Use the lasso machinery as an anchor.
- Define a local search region around that cassette.
- Extract all ORFs in that marked region.
- Ask which ORFs look precursor-like.
---
Presenter notes: This is the main motivating idea and should land before genome-wide discovery. The point is not “scan everything immediately”; it is “start from a biologically marked locus where antiSMASH or related BGC logic already points you.” That gives a confined search space and a realistic precursor-recovery problem.

# Why this complements antiSMASH
- antiSMASH is strong at finding the cassette.
- The precursor itself can still be unclear or missing.
- ORF harvesting fills that precursor-resolution gap.
- This makes the workflow a supplement, not a replacement.
---
Presenter notes: Frame this as augmentation. antiSMASH gets you to the right neighborhood; this approach tries to recover the actual precursor ORF more systematically, especially when annotation is weak or absent.

# PLM-driven recovery in a confined search space
- Build a trusted lasso precursor family.
- Embed that family with a protein language model.
- Score ORFs inside marked regions against the family.
- Recover the most family-like precursor candidates.
---
Presenter notes: Introduce PLM logic here before the full-genome step. In this pipeline that PLM is ESM2. The conceptual message is simple: once you have a small validated family, embedding similarity can prioritize plausible precursors among many local ORFs.

# Pipeline overview: local anchor to scalable discovery
- ORF harvesting
- candidate family
- embeddings and HMM
- retrieval and ranking
- evaluation
---
Presenter notes: Keep this slide minimal. The actual current flow follows the pipeline specs and `configs/e2e_dataset_source_full.yaml`. The important transition is from anchor-local precursor recovery to a more scalable ORF-universe retrieval framework.

# Expanding the search space: ORF harvesting
- Enumerate six-frame ORFs across target contigs.
- Do not rely on CDS annotation alone.
- Keep a stable ORF catalog with coordinates and peptide hashes.
- Index the ORF universe for downstream lookup.
---
Presenter notes: In the current config, `include_cds=false`, so the search space is purely harvested ORFs. ORFs are built genome-by-genome, then merged and indexed in `orfs/orf_index.sqlite`. This is the move from “marked locus” to “what if we searched the whole genome the same way?”

# Building the validated reference bank
- Start from lab-validated lasso cores.
- Match them back to harvested ORFs in dataset genomes.
- Define full precursor ORFs from those matches.
- Use that set as the reference family.
---
Presenter notes: The dataset branch is intentionally separate from the target search space. In the current config, `dataset.source_input_dir=dataset_genomes`, so the reference family is built upstream and does not leak into retrieval.

# Retrieval references: HMM and ESM
- Build an HMM from the family.
- Build an ESM embedding bank from the family.
- Reuse these as the reference representations.
- Keep target ORF embeddings transient.
---
Presenter notes: Current config uses `facebook/esm2_t6_8M_UR50D` and `hmm_profile_mode=build_from_dataset`. Stored artifacts are the family embedding tensor and reference HMM; genome ORF embeddings are computed per job and not kept as pipeline artifacts.

# Retrieval over the ORF universe
- Score every harvested ORF against the family.
- HMM captures profile similarity.
- ESM captures PLM-space similarity.
- Rank top candidates within each genome.
---
Presenter notes: In the current full config, the main retrieval score is `esm_top_n_mean_similarity`. Ranking is per genome, which is the useful discovery view: what are the best precursor candidates in this genome?

# Mechanistic indicator scoring
- Optional rules can score precursor-like structure.
- Evaluate leader/core cleavage hypotheses.
- Export core, leader, cleavage, and confidence.
- Add biology-aware evidence beyond similarity.
---
Presenter notes: This is the clearest way to bring the maturation biology back into scoring. In the current `e2e_dataset_source_full` config, `rules_enabled=false`, so it is better presented as an intended or prototype layer rather than the core evaluated path.

# Supplementary conservation signal
- Conservation is downstream of retrieval.
- It asks whether top hits show extra evolutionary support.
- It is a supplementary filter, not the main discovery engine.
- Useful especially for follow-up interpretation.
---
Presenter notes: De-emphasize this relative to retrieval. The main prototype and evaluation story is the marked-region-to-ORF-universe recovery approach. Conservation is an added idea for prioritization after discovery. In the current config it uses codon-shuffle nulls and CDS-derived codon usage; CDS context matters because an ORF inside a CDS needs a coding-aware background model.

# Evaluation: needle in a haystack
- Hold out one genome.
- Remove that genome's true peptides from the reference bank.
- Rank all ORFs in the held-out genome.
- Measure where the true precursor lands.
---
Presenter notes: This is the main evaluation message. It tests whether PLM-driven retrieval can recover the right precursor-like ORF from a genome-wide ORF universe without trivial leakage. Current config uses leave-one-genome-out ESM retrieval with `search_scope=genome_wide` and reports top1/top5/top10/top50 behavior.

# Take-home message
- Start from machinery-marked loci.
- Recover precursor candidates with PLM-guided ORF scoring.
- Scale the same logic to genome-wide ORF discovery.
- Use conservation as optional follow-up support.
---
Presenter notes: If you want one closing sentence: this is a prototype for precursor recovery that starts where BGC tools are strongest, fills in the missing precursor layer, and then asks how far the same retrieval logic can generalize beyond the marked region.

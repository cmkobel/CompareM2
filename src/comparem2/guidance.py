"""What each tool does, and how to read what it produced.

The report is the product, and a table of numbers nobody can interpret is not a
result. This module carries the explanatory half: for every tool, what question
it answers, how it works, what the specific columns on screen mean, and what
would make a conclusion drawn from them indefensible.

**Why this is not in `catalogue.py`.** A tool's spec there is ~20 lines of
executable detail: the command line, which DESIGN.md calls the largest single
risk in the rewrite. Burying that under prose written for a different audience
would hide the thing developers actually edit. The two change for different
reasons, so they live apart; `test_every_tool_has_guidance` keeps the split
honest by failing when a tool is added without its explanation.

**Sourcing rule.** Every number here was copied from the tool's own paper and
checked back against the PDF text. Where a statement is ordinary methodological
caution rather than something a paper establishes, it says so in the sentence.
A reader cannot audit a claim whose provenance is hidden, and an unattributed
caveat that sounds like a finding is worse than no caveat.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Citation:
    """One paper. `note` carries anything that qualifies what to cite."""

    text: str
    doi: str
    note: str = ""

    @property
    def url(self) -> str:
        return f"https://doi.org/{self.doi}"


@dataclass(frozen=True)
class Guidance:
    """The explanatory content for one tool.

    `reading` is the load-bearing field: pairs of (what is on screen, what it
    means). It is keyed to the columns the report actually renders rather than
    to everything the tool can emit, because guidance for output the reader
    cannot see is just more text to skip.
    """

    blurb: str  # what question this answers, for a non-bioinformatician
    method: str  # how it actually works, from the paper
    reading: tuple[tuple[str, str], ...]
    caveats: tuple[str, ...]
    citation: Citation
    # Underlying methods that deserve credit in their own right: the algorithm
    # a wrapper wraps, the database a classifier classifies against.
    also: tuple[Citation, ...] = field(default_factory=tuple)
    # The files worth taking somewhere else, as (name, what is in it), relative
    # to the tool's own directory; `{sample}` is the genome's name. Every output
    # the spec declares has to be here, and a test says so. The rest are files
    # the tool writes anyway, each seen in a real run rather than taken from its
    # manual. Read by docs/generate.py, and not shown in the report.
    files: tuple[tuple[str, str], ...] = ()


# --- Papers ---------------------------------------------------------
# Named so a citation used by more than one tool is written once.

SEQKIT = Citation("Shen W, Le S, Li Y, Hu F (2016) SeqKit: a cross-platform and "
                  "ultrafast toolkit for FASTA/Q file manipulation. PLOS ONE 11:e0163962",
                  "10.1371/journal.pone.0163962")
SEQKIT2 = Citation("Shen W, Sipos B, Zhao L (2024) SeqKit2: a Swiss army knife for "
                   "sequence and alignment processing. iMeta 3:e191",
                   "10.1002/imt2.191")
CHECKM2 = Citation("Chklovski A, Parks DH, Woodcroft BJ, Tyson GW (2023) CheckM2: a "
                   "rapid, scalable and accurate tool for assessing microbial genome "
                   "quality using machine learning. Nature Methods 20:1203–1212",
                   "10.1038/s41592-023-01940-w",
                   note="The PDF shipped alongside this report is the bioRxiv preprint "
                        "(doi:10.1101/2022.07.11.499243); cite the published paper.")
DIAMOND = Citation("Buchfink B, Reuter K, Drost H-G (2021) Sensitive protein alignments "
                   "at tree-of-life scale using DIAMOND. Nature Methods 18:366–368",
                   "10.1038/s41592-021-01101-x")
GTDBTK = Citation("Chaumeil P-A, Mussig AJ, Hugenholtz P, Parks DH (2022) GTDB-Tk v2: "
                  "memory friendly classification with the Genome Taxonomy Database. "
                  "Bioinformatics 38:5315–5316",
                  "10.1093/bioinformatics/btac672")
GTDB = Citation("Parks DH, Chuvochina M, Rinke C, Mussig AJ, Chaumeil P-A, Hugenholtz P "
                "(2022) GTDB: an ongoing census of bacterial and archaeal diversity "
                "through a phylogenetically consistent, rank normalized and complete "
                "genome-based taxonomy. Nucleic Acids Research 50:D785–D794",
                "10.1093/nar/gkab776",
                note="Cite alongside GTDB-Tk, and record the release: this run used r232.")
BAKTA = Citation("Schwengers O, Jelonek L, Dieckmann MA, Beyvers S, Blom J, Goesmann A "
                 "(2021) Bakta: rapid and standardized annotation of bacterial genomes "
                 "via alignment-free sequence identification. Microbial Genomics 7:000685",
                 "10.1099/mgen.0.000685")
PRODIGAL = Citation("Hyatt D, Chen G-L, LoCascio PF, Land ML, Larimer FW, Hauser LJ "
                    "(2010) Prodigal: prokaryotic gene recognition and translation "
                    "initiation site identification. BMC Bioinformatics 11:119",
                    "10.1186/1471-2105-11-119")
PYRODIGAL = Citation("Larralde M (2022) Pyrodigal: Python bindings and interface to "
                     "Prodigal. Journal of Open Source Software 7:4296",
                     "10.21105/joss.04296")
AMRFINDER = Citation("Feldgarden M, Brover V, Gonzalez-Escalona N, et al. (2021) "
                     "AMRFinderPlus and the Reference Gene Catalog facilitate examination "
                     "of the genomic links among antimicrobial resistance, stress "
                     "response, and virulence. Scientific Reports 11:12728",
                     "10.1038/s41598-021-91456-0")
AMRFINDER_VAL = Citation("Feldgarden M, Brover V, Haft DH, et al. (2019) Validating the "
                         "AMRFinder tool and resistance gene database by using "
                         "antimicrobial resistance genotype-phenotype correlations in a "
                         "collection of isolates. Antimicrobial Agents and Chemotherapy "
                         "63:e00483-19",
                         "10.1128/AAC.00483-19",
                         note="The source of the genotype-phenotype concordance figures.")
PUBMLST = Citation("Jolley KA, Bray JE, Maiden MCJ (2018) Open-access bacterial "
                   "population genomics: BIGSdb software, the PubMLST.org website and "
                   "their applications. Wellcome Open Research 3:124",
                   "10.12688/wellcomeopenres.14826.1",
                   note="tseemann/mlst is unpublished; this is the nomenclature it "
                        "types against, and what should be cited for an ST.")
MASHTREE = Citation("Katz LS, Griswold T, Morrison SS, et al. (2019) Mashtree: a rapid "
                    "comparison of whole genome sequence files. Journal of Open Source "
                    "Software 4:1762",
                    "10.21105/joss.01762")
MASH = Citation("Ondov BD, Treangen TJ, Melsted P, et al. (2016) Mash: fast genome and "
                "metagenome distance estimation using MinHash. Genome Biology 17:132",
                "10.1186/s13059-016-0997-x",
                note="Mashtree is a wrapper; this is where the distance measure is.")
TREECLUSTER = Citation("Balaban M, Moshiri N, Mai U, Jia X, Mirarab S (2019) TreeCluster: "
                       "clustering biological sequences using phylogenetic trees. "
                       "PLOS ONE 14:e0221068",
                       "10.1371/journal.pone.0221068")
SKANI = Citation("Shaw J, Yu YW (2023) Fast and robust metagenomic sequence comparison "
                 "through sparse chaining with skani. Nature Methods 20:1661–1665",
                 "10.1038/s41592-023-02018-3")
PANAROO = Citation("Tonkin-Hill G, MacAlasdair N, Ruis C, et al. (2020) Producing "
                   "polished prokaryotic pangenomes with the Panaroo pipeline. "
                   "Genome Biology 21:180",
                   "10.1186/s13059-020-02090-4")
CDHIT = Citation("Fu L, Niu B, Zhu Z, Wu S, Li W (2012) CD-HIT: accelerated for "
                 "clustering the next-generation sequencing data. Bioinformatics "
                 "28:3150–3152",
                 "10.1093/bioinformatics/bts565")
MAFFT = Citation("Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software "
                 "version 7: improvements in performance and usability. Molecular "
                 "Biology and Evolution 30:772–780",
                 "10.1093/molbev/mst010")
SNPDISTS = Citation("Seemann T, Klötzl F, Page AJ. snp-dists: pairwise SNP distance "
                    "matrix from a FASTA sequence alignment (software)",
                    "10.5281/zenodo.1411986",
                    note="snp-dists has no paper. There is no published description of "
                         "its algorithm, defaults or validation, so cite the software DOI.")
FASTTREE = Citation("Price MN, Dehal PS, Arkin AP (2010) FastTree 2 — approximately "
                    "maximum-likelihood trees for large alignments. PLOS ONE 5:e9490",
                    "10.1371/journal.pone.0009490")
CARVEME = Citation("Machado D, Andrejev S, Tramontano M, Patil KR (2018) Fast automated "
                   "reconstruction of genome-scale metabolic models for microbial species "
                   "and communities. Nucleic Acids Research 46:7542–7553",
                   "10.1093/nar/gky537")
FBA = Citation("Orth JD, Thiele I, Palsson BØ (2010) What is flux balance analysis? "
               "Nature Biotechnology 28:245–248",
               "10.1038/nbt.1614",
               note="The method behind the biosynthesis section: a linear program over "
                    "a steady-state stoichiometric network. Not a CompareM2 contribution.")
IML1515 = Citation("Monk JM, Lloyd CJ, Brunk E, et al. (2017) iML1515, a knowledgebase "
                   "that computes Escherichia coli traits. Nature Biotechnology 35:904–908",
                   "10.1038/nbt.3956",
                   note="Not run by the pipeline. It is the manually curated model the "
                        "biosynthesis probe was validated against: the E. coli drafts in "
                        "that section are checked against its answer, adenosylcobalamin "
                        "the one compound neither makes.")
BOWERS = Citation("Bowers RM, Kyrpides NC, Stepanauskas R, et al. (2017) Minimum "
                  "information about a single amplified genome (MISAG) and a "
                  "metagenome-assembled genome (MIMAG) of bacteria and archaea. "
                  "Nature Biotechnology 35:725–731",
                  "10.1038/nbt.3893",
                  note="The standard the mimag table applies. Not a tool, and nothing "
                       "it defines is run: the tiers are read off CheckM2's and "
                       "Bakta's output.")


GUIDANCE: dict[str, Guidance] = {

    "seqkit": Guidance(
        blurb="Measures the physical shape of each assembly: how many pieces it is in, "
              "how long they are, and how much of each is G or C. It answers whether an "
              "assembly is one clean piece or a thousand fragments. It says nothing "
              "about whether that assembly is complete or correct.",
        method="A single pass of `seqkit fx2tab --name --length --gc` writes one row per "
               "fasta record with its length and GC. Contig count, total length, largest "
               "contig, N50 and mean GC are all arithmetic done on those rows afterwards.",
        reading=(
            ("Contigs",
             "The number of fasta records, which for a draft assembly is a fragmentation "
             "count. A closed genome gives one record per replicon. Neither SeqKit paper "
             "offers a threshold for 'too many', so judge it against the other genomes "
             "here."),
            ("Total length",
             "Compare against the expected genome size for the taxon: far above suggests "
             "contamination or a merged bin, far below an incomplete assembly. N characters "
             "padding scaffold gaps are counted as bases, so this can overstate what was "
             "actually sequenced."),
            ("Largest / N50",
             "N50 is the length at which contigs that size or longer cover half the "
             "assembly. When Largest, N50 and Total length converge, the assembly is "
             "essentially one piece. Discarding short contigs raises N50 without improving "
             "anything, and N50 only compares between genomes of similar total size."),
            ("GC %",
             "Length-weighted: it is the GC of the whole assembly and not the mean of "
             "per-contig values, so a small plasmid cannot drag it around. Within a "
             "species this is tight; a genome sitting well off its neighbours here is "
             "worth a second look."),
            ("The figure",
             "One bar per genome, one segment per fasta record in file order, width by "
             "length and colour by that record's own GC. Colours are relative to this run, "
             "not an absolute GC scale. A segment whose colour breaks the pattern is a "
             "prompt to check for a plasmid, phage or contaminant. It is not evidence "
             "of one."),
        ),
        files=(
            ("contigs.tsv",
             "One row per contig: name, length in bases, GC in percent. No "
             "header row."),
        ),
        caveats=(
            "A contiguous assembly is not a complete or uncontaminated one: completeness "
            "and contamination come from CheckM2 and identity from GTDB-Tk, not from here.",
            "The SeqKit2 paper states empty files are \"allowed and omitted without "
            "reporting errors\", so a truncated assembly yields no rows instead of a "
            "failure, and simply disappears from this table.",
            "Neither paper defines an acceptable contig count, N50 or GC deviation. They "
            "are software papers about speed and features, so any cut-off you apply comes "
            "from your own expectations for the organism.",
        ),
        citation=SEQKIT2,
        also=(SEQKIT,),
    ),

    "checkm2": Guidance(
        blurb="Answers whether a genome is good enough to use, by estimating how much of "
              "the organism's genome you recovered (completeness) and how much extra or "
              "duplicated material came with it (contamination).",
        method="Genes are called with Prodigal and annotated against a reference database "
               "with DIAMOND; those annotations plus genome length and coding statistics "
               "feed machine-learning regression models trained on simulated genomes of "
               "known quality. There is no taxonomic assignment step at any point.",
        reading=(
            ("Completeness",
             "Green is >90%, amber 50–90% (90.0% itself is amber), red <50%: the "
             "MIMAG bands the paper uses. Mean absolute error was 2.1±2.9% on high-quality genomes and 3.1±3.3% "
             "on medium, low-quality and highly contaminated ones, so a 92% and a 94% "
             "genome are not meaningfully different."),
            ("Contamination",
             "The predicted percentage of material that does not belong, including a second "
             "copy of something already present. Green is <5%, amber 5–10%, red ≥10%; "
             "the paper treats >10% as its own category rather than a quality tier. "
             "Mean absolute error was 1.2±1.3 on high-quality genomes."),
            ("The contamination bar",
             "Scaled ×5 by this report so that values of 1–2% stay visible. Compare the "
             "printed numbers, never the bar widths."),
            ("Green and green is not MIMAG high quality",
             "The paper is explicit that \"CheckM2 does not detect nor rely on other MIMAG "
             "factors such as full-length 16S RNA or the presence of tRNAs\". These colours "
             "cover only the completeness and contamination half of that standard. When "
             "Bakta has run too, the mimag table at the top of the report applies the "
             "whole of it."),
            ("Disagreement with a published CheckM1 number",
             "Expected, and usually CheckM2 is the one to trust. Across GTDB r202 the two "
             "agreed within 1% for 73% of completeness calls. The systematic exceptions are "
             "reduced genomes: on Patescibacteria, Dependentiae and Iainarchaeota CheckM2's "
             "error was 6.4±4.5 against CheckM1's 19.7±12.1, and on curated complete "
             "endosymbionts CheckM2 averaged 71% completeness where CheckM1 gave 39%."),
        ),
        files=(
            ("quality_report.tsv",
             "One row per genome: completeness, contamination, and statistics "
             "such as N50, genome size and coding density."),
        ),
        caveats=(
            "Contamination is a predicted percentage, not a diagnosis: with no taxonomic "
            "step, CheckM2 cannot say which contigs are foreign or where they came from.",
            "Both numbers carry roughly 1–3 percentage points of residual error and the "
            "paper gives no per-genome confidence interval, so ranking genomes by small "
            "differences is not defensible.",
            "Training simulated contamination from 0% to 35%, so a value far above that "
            "range is an extrapolation. That is our reading of the training range, not a "
            "claim the paper makes.",
        ),
        citation=CHECKM2,
        also=(DIAMOND,),
    ),

    "gtdbtk": Guidance(
        blurb="Gives each assembly a seven-rank name, domain down to species, by placing "
              "it in the GTDB reference tree and comparing it to the nearest reference "
              "genome. The useful question it answers is how far down the ranks that name "
              "can actually be trusted.",
        method="Marker genes (120 bacterial, 122 archaeal) are extracted and aligned, and "
               "the genome is placed in the reference tree of its domain. ANI to a species "
               "representative decides the species, and relative evolutionary divergence "
               "decides the ranks above it. A genome whose ANI already settles the species "
               "is named from that and not placed at all. The papers describe placement "
               "with pplacer, for bacteria into a backbone tree and then a class-level "
               "subtree; by its release notes, GTDB-Tk has since 2.9.0 used gPlace and the "
               "full bacterial tree.",
        reading=(
            ("classification",
             "An empty rank (a bare `s__` at the end) means GTDB-Tk would not commit "
             "there, usually because no reference was close enough on ANI. That is a "
             "result, not a failure: it says the genome is novel relative to this release. "
             "An alphanumeric name like `s__UBA1234 sp002345675` is a real GTDB species, "
             "not missing data; 77.0% of R06-RS202 species clusters carry such a name."),
            ("closest_genome_ani and closest_genome_af",
             "ANI is identity to the nearest reference; AF is how much of the two genomes "
             "could be aligned to compute it. Both matter: high ANI over a small AF is not "
             "evidence of the same species. Read 95–96% as the conventional species line "
             "and the high 80s to low 90s as a genus-level relative at best."),
            ("closest_genome_reference_radius",
             "The species-specific ANI cut-off of the reference that matched, not a global "
             "constant. Compare closest_genome_ani against this number rather than against "
             "95; GTDB treats a radius above 95% as an exceptional case."),
            ("red_value and classification_method",
             "classification_method says whether an ANI match or topological placement "
             "produced the name. When it is placement, red_value is the divergence of the "
             "placement node on a 0-to-1 scale. Treat it as an audit trail and not a score "
             "to threshold. Neither paper publishes the per-rank RED intervals, so you "
             "cannot recompute the decision from this column."),
            ("msa_percent",
             "How much of the marker alignment this genome contributed. A low value means "
             "missing markers (fragmented, contaminated, or genuinely divergent) and a "
             "correspondingly weaker placement. No paper gives a cut-off, so read it "
             "comparatively and next to your CheckM2 completeness."),
        ),
        files=(
            ("gtdbtk.summary.tsv",
             "One row per genome, bacteria and archaea in one table: the "
             "classification, the closest reference and its ANI, and how the "
             "name was reached."),
            ("classify/gtdbtk.bac120.classify.tree",
             "The bacterial reference tree with your genomes in it, as Newick; "
             "`ar53` in the name for archaea. Written only when a genome had "
             "to be placed, so a set that ANI settles has none."),
        ),
        caveats=(
            "The species line is pragmatic, not biological: GTDB found no genetic "
            "discontinuity below 95% ANI, and 2.2% of species contain a genome at or above "
            "95% ANI to a different species, so 93–95% to the nearest reference is "
            "genuinely ambiguous and should not be reported as a confident species call.",
            "The name is pinned to a release, and GTDB rewrites itself: 0.26% of genomes "
            "move species cluster between releases on average. Record the release or the "
            "result is not reproducible.",
            "A species-level hit is not evidence of a cultured relative: over 50% of "
            "bacterial taxa at every rank consist only of MAGs and/or SAGs, so the matched "
            "reference may itself be a bin with no phenotype behind it.",
            "The only two genuinely conflicting calls in GTDB-Tk's own comparison of its v1 against its v2 were "
            "both poor-quality genomes, so read a surprising name next to CheckM2 and "
            "msa_percent before trusting it.",
        ),
        citation=GTDBTK,
        also=(GTDB,),
    ),

    "bakta": Guidance(
        blurb="Works out where the genes are in each assembly and what they are called. "
              "The counts here are the structural result; the annotation itself is what "
              "AMRFinder, Panaroo and CarveMe read later in this report.",
        method="Structural calls come from specialist tools: Prodigal for protein-coding "
               "genes (via the pyrodigal binding), tRNAscan-SE, Aragorn, Infernal against "
               "Rfam, PILER-CR. Naming is where Bakta differs from Prokka: it hashes each "
               "predicted protein and looks the hash up in a pre-built database, sending "
               "only the leftovers to DIAMOND against UniRef90 then UniRef50, so no taxon "
               "has to be specified.",
        reading=(
            ("CDS",
             "For scale, on the paper's benchmark E. coli genome Bakta called 5841 CDS "
             "against 5794 from NCBI's PGAP and 5754 from Prokka. Read this next to CheckM2 "
             "completeness and assembly size: well below expectation usually means a "
             "fragmented assembly rather than gene loss, well above means a contaminated "
             "bin. Genes under 30 codons are largely invisible, since Prodigal only scores "
             "open reading frames above 90 bp."),
            ("tRNA and rRNA",
             "On the benchmark genome all four annotators compared gave equal or comparable "
             "counts, so this is not where annotators differ; it mostly reflects assembly "
             "completeness. rRNA operons are near-identical repeats that routinely collapse "
             "in short-read assemblies, so a low rRNA count is more often an assembly "
             "artefact than biology (general caution, not a claim of the paper)."),
            ("Other features",
             "A sum over unlike categories (tmRNA, ncRNA genes and regulatory regions, "
             "CRISPR arrays, gaps, origins), normally dominated by non-coding RNA. The "
             "benchmark genome had 223 ncRNA genes and 66 regulatory regions. Because it "
             "mixes categories, a difference here is not interpretable on its own."),
            ("What this table does not show",
             "The functional annotation, which is the part the paper actually benchmarks: "
             "the fraction of CDS left as 'hypothetical protein', and the COG, EC and GO "
             "assignments. Those are in the Bakta output files."),
        ),
        files=(
            ("{sample}.gff3",
             "The annotation, with the contig sequences at the end. Panaroo "
             "reads this one."),
            ("{sample}.faa",
             "The predicted proteins. AMRFinderPlus and CarveMe read this one."),
            ("{sample}.gbff",
             "The annotation as GenBank; `.embl` beside it is the same as "
             "EMBL."),
            ("{sample}.tsv",
             "One row per feature: position, locus tag, gene, product and "
             "database cross-references."),
            ("{sample}.ffn",
             "The nucleotide sequences of the features."),
            ("{sample}.fna",
             "The contigs under the names Bakta gives them, `contig_1` and so "
             "on, which the other Bakta files use. Your own names are in the "
             "input file."),
        ),
        caveats=(
            "This run uses Bakta's light database and the paper characterises only the full "
            "one (53 GB), so its functional-annotation figures (10.6% hypothetical "
            "proteins, 94.2% of CDS identified) cannot be assumed to hold here. Since "
            "Bakta finds small proteins only by matching known sequences and \"is not able "
            "to predict these small protein coding genes de novo either\", a smaller "
            "database can only find fewer of them.",
            "CDS counts are annotator-specific: on the same 35 genomes DFAST called 127,053, "
            "Prokka 130,360 and Bakta 130,683. Compare within this run, not against a number "
            "produced elsewhere.",
            "Annotation quality collapses for organisms poorly represented in public "
            "databases. Across 362 GenBank genomes of undefined genera the per-genome "
            "identification rate ran from 0 to 99.9% with a median of 10.4%, so for a MAG "
            "from an uncharacterised lineage a high CDS count says little about how much of "
            "it is functionally described.",
            "Only the assembly is passed, with no replicon metadata, so on a closed genome "
            "a gene crossing the sequence start appears as two CDS entries rather than one.",
        ),
        citation=BAKTA,
        also=(PRODIGAL, PYRODIGAL, DIAMOND),
    ),

    "amrfinder": Guidance(
        blurb="Reports which known antimicrobial-resistance genes are present in each "
              "genome, against NCBI's curated Reference Gene Catalog. Because `--plus` is "
              "passed, biocide, metal and virulence genes come with them. It tells you "
              "what resistance machinery a genome encodes, not what the isolate will do "
              "in a susceptibility test.",
        method="Predicted proteins are searched with BLASTP against curated reference "
               "proteins and with HMMER against family HMMs carrying manually curated "
               "cutoffs; a hierarchy of gene families then gives the most specific name the "
               "sequence actually supports rather than just the closest hit. This pipeline "
               "runs protein-only with `--plus` and no `--organism`.",
        reading=(
            ("Total",
             "Reported hits, not distinct phenotypes. Genes of one operon count separately: "
             "a single vancomycin-resistance cluster appears as five rows (vanR-A, vanS-A, "
             "vanH-A, vanA, vanX-A)."),
            ("Class columns",
             "The broad drug class the element contributes to; slash-joined labels mean the "
             "reference gene is annotated to all of them. Curators use a broad label "
             "deliberately where \"the literature is unclear, contradictory as to resistance "
             "phenotype, or the effect of the element is highly dependent on strain or "
             "species background\", so breadth signals uncertainty about phenotype and not "
             "breadth of resistance."),
            ("Non-antibiotic columns",
             "Because `--plus` is on, this table mixes antibiotic resistance with stress "
             "response: the catalog held 52 biocide, 8 heat and 148 metal resistance genes. "
             "A COPPER/SILVER hit says nothing about antibiotics."),
            ("Empty cells",
             "Weaker evidence than a hit. Only genes in the catalog can be found, and "
             "carrying nothing is an ordinary result: 34.2% of the 6,242 validation "
             "isolates were pansusceptible."),
            ("Method, %Coverage and %Identity",
             "In the per-genome TSV rather than this table, and they decide how much to "
             "trust a cell. EXACTP or ALLELEP is a full-length identical match; BLASTP is "
             "above cutoff but not identical; PARTIALP means under 90% of the reference "
             "length. A PARTIALP hit at 51% coverage is a fragment just above the 50% floor, "
             "not a demonstrated functional gene."),
        ),
        files=(
            ("amrfinder.tsv",
             "One row per hit: element, class, method, coverage and identity. "
             "The protein ids are Bakta's locus tags."),
        ),
        caveats=(
            "A hit is a gene, not a phenotype. The authors state the mission is to identify "
            "proteins with the capacity to contribute to resistance, and that the phenotype "
            "also depends on expression and on factors outside the tool's scope such as "
            "porin mutations and efflux overexpression.",
            "The 98.4% genotype-phenotype concordance was measured across 87,679 "
            "susceptibility tests in only Salmonella, Campylobacter and E. coli, on a "
            "collection partly selected for resistant isolates. The authors say this "
            "\"might overestimate the overall PPV while underestimating the NPV\" and might "
            "not hold in other species. Per isolate rather than per test, 17% had at least "
            "one mismatch.",
            "Protein-only mode with no --organism screens no point mutations, so mutational "
            "resistances are invisible here. Campylobacter fluoroquinolone and macrolide "
            "resistance is almost entirely gyrA T86I and 23S A2075G, and none of it would "
            "show up. It also cannot flag internal stops or frameshifts.",
            "Calls are made on Bakta's predicted proteins, so a gene annotation missed or "
            "truncated cannot be reported; the authors note assembly-based systems \"can be "
            "only as good as the genomic data they are assessing\".",
        ),
        citation=AMRFINDER,
        also=(AMRFINDER_VAL,),
    ),

    "mlst": Guidance(
        blurb="Puts a short, globally shared name on each genome: a sequence type, which "
              "labels the exact combination of alleles at a handful of housekeeping genes. "
              "It answers whether this genotype has been seen and named before, not how "
              "closely related two genomes are.",
        method="Each assembly is BLAST-searched against PubMLST's catalogue of known allele "
               "sequences; every locus gets the identifier of the allele it matches, and "
               "that combination is looked up in the scheme's profile table. The ST exists "
               "only if a curator has already registered that profile. These identifiers "
               "are curated nomenclature, not a computed measurement.",
        reading=(
            ("Scheme",
             "Which PubMLST scheme was auto-detected, per genome. No scheme is forced here, "
             "so different rows may carry different schemes. Two rows are only comparable "
             "if this column reads the same. PubMLST hosted schemes for over 100 species or "
             "genera, so a genome outside that coverage shows `-` and nothing useful "
             "elsewhere in the row."),
            ("Sequence type",
             "An index into that scheme's profile table, nothing more. ST 5 in one scheme "
             "has no relationship to ST 5 in another, and the numbers carry no ordering: "
             "ST 78 is not between ST 77 and ST 79. A `-` means the allele combination was "
             "not in the table: either a locus failed to call, or the combination is novel "
             "and would need submitting to PubMLST to get a number."),
            ("Alleles",
             "One entry per locus. Classical MLST indexes \"multiple, but few (six or "
             "seven), housekeeping gene fragments\", so expect roughly that many. The number "
             "in brackets is a catalogue identifier assigned at curation, not a similarity "
             "score: allele 4 is no more similar to allele 5 than to allele 100."),
            ("A dash at a locus",
             "More often a contig break than real gene loss. The paper is explicit that a "
             "core gene can be absent from a WGS dataset through \"technical issues due to "
             "incomplete\" assembly, so check contiguity before concluding a genome is "
             "untypeable. Any missing or inexact locus normally means no ST."),
        ),
        files=(
            ("mlst.tsv",
             "One row per genome: path, scheme, sequence type, then one column "
             "per allele. No header row."),
        ),
        caveats=(
            "An ST is meaningless without its scheme. A scheme is an arbitrary grouping of "
            "loci chosen for a purpose, with no limit on how many exist, so STs must never "
            "be compared across schemes, species, or databases. Salmonella and E. coli are "
            "hosted on Enterobase and only mirrored into PubMLST.",
            "Six or seven housekeeping genes is a coarse ruler: the paper's own argument is "
            "that outbreak-level resolution needs cgMLST or wgMLST at ~1500–2000 loci, where "
            "point-source outbreaks are called at five or fewer allele differences. Two "
            "genomes sharing an ST are the same lineage, not the same isolate; use the ANI, "
            "SNP-distance or tree sections for relatedness.",
            "Allele and ST numbers come from a static PubMLST copy bundled with the "
            "installed tool while PubMLST itself grows continuously, so a profile with no ST "
            "today may acquire one later. Record the tool and database version alongside any "
            "published ST. (From how the tool is packaged, not from the paper.)",
        ),
        citation=PUBMLST,
    ),

    "mashtree": Guidance(
        blurb="Draws a tree of all the genomes at once without aligning anything, by "
              "compressing each assembly into a fingerprint of hashed k-mers and turning "
              "the fraction two genomes share into a distance. It answers roughly which "
              "genomes group together, in seconds.",
        method="Mash hashes every canonical 21-mer and keeps the 10,000 smallest hashes as "
               "each genome's sketch; the fraction two sketches share estimates the Jaccard "
               "index, which becomes the Mash distance D = −(1/k)·ln(2j/(1+j)). Mashtree "
               "feeds that all-against-all matrix to QuickTree's neighbour-joining.",
        reading=(
            ("Horizontal branch length",
             "Mash distance, which tracks 1 − ANI with a root-mean-square error of 0.00274 "
             "against alignment-based ANI at k=21 on 500 Escherichia genomes. As a rule of "
             "thumb from the same paper, a total path of about 0.05 corresponds to roughly "
             "95% ANI. Vertical spacing only keeps labels apart and means nothing."),
            ("No scale bar",
             "The phylogram is scaled to fit the page. Branch lengths are comparable to each "
             "other but no absolute distance can be read off the picture; the numbers are "
             "in the newick file."),
            ("No support values",
             "Not a rendering omission. Mashtree implements bootstrapping and jackknifing, "
             "but this pipeline runs plain `mashtree`, so nothing was resampled. Treat every "
             "split as untested: a group that looks tight here has not been shown to be "
             "stable."),
            ("The leftmost node",
             "A drawing convention, not an inferred ancestor: neighbour-joining output is "
             "unrooted. Do not read 'earliest-branching' off the left edge."),
        ),
        files=(
            ("mashtree.newick",
             "The tree, with Mash distances as branch lengths."),
        ),
        caveats=(
            "This is not a phylogeny and the authors say so: Katz et al. write \"Although "
            "Mashtree does not infer phylogeny\", and Ondov et al. \"emphasize that Mash is "
            "not explicitly designed for phylogeny reconstruction\". Use it to triage and "
            "group; use the core-genome tree for any evolutionary claim.",
            "Mash distance measures resemblance of whole k-mer sets, so it moves with gene "
            "content and genome size as well as with point mutations. Mash deliberately "
            "penalises size differences. A more fragmented or contaminated genome will shift "
            "for reasons that are not divergence, so cross-check CheckM2 and the assembly "
            "sizes before believing an odd placement.",
            "Recombination is the other reason a placement can be odd, and the one CheckM2 "
            "cannot rule out. Because the comparison is over whole k-mer sets, a genome "
            "carrying a large block acquired from another lineage moves towards that "
            "lineage, and its position then describes the mosaic rather than a vertical "
            "history. The core-gene tree is not a way out, since it inherits the same "
            "problem. Masking the imported region is, and this pipeline does not do it "
            "(general caution, not a Mashtree finding).",
            "The demonstrated accuracy is for closely related genomes: the ANI correlation "
            "was shown over 90–100% ANI and degrades beyond it as the variance of the "
            "estimate grows. Deep splits in a mixed-genus set are the least trustworthy part "
            "of the drawing.",
        ),
        citation=MASHTREE,
        also=(MASH,),
    ),

    "treecluster": Guidance(
        blurb="Chops the mashtree into groups so each genome gets a cluster label instead "
              "of you having to eyeball the tree. Two genomes share a cluster only if they "
              "sit within 0.05 of each other along that tree.",
        method="It solves a min-cut partitioning problem: cut the fewest edges so every "
               "resulting group stays under a diversity limit. This pipeline uses "
               "`--method max_clade --threshold 0.05`, which limits the longest leaf-to-leaf "
               "path inside a group and additionally requires each group to be a clade, "
               "meaning a node plus all its descendants.",
        reading=(
            ("ClusterNumber",
             "An arbitrary integer with no ordering or meaning beyond grouping. Each cluster "
             "is a clade of the mashtree whose widest internal leaf-to-leaf distance is at "
             "most 0.05. That clade requirement is what max_clade buys over plain `max`, "
             "which allows any connected piece of the tree."),
            ("ClusterNumber = −1",
             "Not an error code. TreeCluster writes −1 for every genome that ended up alone, "
             "so all −1 rows are separate singletons rather than one large cluster. "
             "Singletons are routine: 27% of clusters were singletons in the paper's 16S "
             "benchmark at threshold 0.09."),
            ("The coloured leaves in the mashtree section",
             "The same assignments, painted onto the tree they were cut from. They summarise "
             "that drawing; they are not independent evidence about it. A leaf left in the "
             "default colour means its name did not match a row here: a naming mismatch, "
             "not a biological result."),
        ),
        files=(
            ("treecluster.tsv",
             "One row per genome: its name and cluster number, where -1 is a "
             "genome on its own."),
        ),
        caveats=(
            "The 0.05 threshold is in the branch-length units of the tree it was handed, "
            "which are mash distances, so it means no two genomes in a cluster are more "
            "than 0.05 apart along that tree. It is not 95% ANI and not a species "
            "boundary; the paper "
            "uses a similarity threshold precisely \"to avoid the notoriously difficult "
            "problem of defining species for microbial organisms\".",
            "Clusters are an artefact of the threshold, not discovered structure: the "
            "paper's own sweep from 0.005 to 0.15 moved the answer from 181,574 to 10,112 "
            "clusters. Re-run at neighbouring thresholds and see which pairs stay together "
            "before reporting a grouping; the clustering itself takes seconds.",
            "The optimal clustering is not unique. The number of equally optimal partitions "
            "can be exponential in the number of leaves, so a genome sitting at the "
            "threshold boundary has one of several equally valid assignments.",
            "TreeCluster never looks at the genomes, only the tree, so any error in the "
            "sketching or the neighbour-joining topology is inherited whole. These clusters "
            "cannot be more reliable than the mashtree they came from.",
        ),
        citation=TREECLUSTER,
    ),

    "skani": Guidance(
        blurb="Computes average nucleotide identity between every pair of genomes: the "
              "percent identity over the parts that share ancestry. The shaded matrix is "
              "the fastest way to spot duplicates, see which inputs are the same species, "
              "and find the odd one out.",
        method="A sparse subset of k-mers is chained to locate orthologous regions, the "
               "query is cut into 20-kb chunks, and identity is estimated per chunk from the "
               "fraction of seeds that anchor into a chain, then averaged and debiased "
               "against a MUMmer-based reference. Because identity is measured only inside "
               "regions that chain, sequence missing from an incomplete assembly does not "
               "drag ANI down the way it does for pure sketching.",
        reading=(
            ("Cells of the ANI matrix",
             "Estimated percent identity over the regions that could be matched. This "
             "matrix is symmetric, since the value \"does not depend on the order of the "
             "inputs\", unlike the aligned-fraction matrix below it. The "
             "paper refers to \"the standard 95% ANI species threshold\" as the convention "
             "for calling two genomes the same species, and describes the estimator as "
             "accurate at ANI ≥ ~82%, so this is a within-species and near-species "
             "instrument."),
            ("The shading range",
             "Stretched to the lowest value actually present, not a fixed scale. If every "
             "genome is one species the scale may run 98–100% and tiny differences will look "
             "dramatic; add one distant genome and everything else washes out. Read the "
             "numbers; colour only ranks them within this run."),
            ("Empty or near-zero cells",
             "skani declines to report a pair when the marker screen puts putative ANI below "
             "80% or the aligned fraction is under ~15%. So a blank means 'too little "
             "detectable homology to estimate' and not '0% identical', and it carries no "
             "information about how distant the pair actually is."),
            ("Differences inside the 98–100% band",
             "Against a BLAST-style baseline on 4,350 E. coli genomes skani gave Pearson R "
             "and mean absolute error of (0.981, 0.131), so gaps of one or two tenths of an "
             "ANI point are inside the method's own error. On a diverse all-to-all set "
             "spanning lower identities the same statistics were (0.976, 1.279)."),
            ("The aligned fraction matrix",
             "The second matrix, and the half of the answer ANI alone does not give: how "
             "much of each genome the matched regions actually cover. It is not symmetric, "
             "because the fraction is relative to each genome's own size: a small genome "
             "fully contained in a larger one reads high in one direction and low in the "
             "other. skani emits an ANI once this reaches only about 15%, so a high "
             "identity over a low aligned fraction can be a shared plasmid, prophage or "
             "conserved core rather than whole-genome relatedness."),
        ),
        files=(
            ("ani.tsv",
             "Every pair's ANI in percent, as a square matrix. The first line "
             "is the number of genomes, each row starts with a path, and the "
             "columns are in the same order as the rows."),
            ("ani.tsv.af",
             "The aligned fraction in percent, in the same layout. It is not "
             "symmetric."),
        ),
        caveats=(
            "Neither matrix is a phylogeny and neither resolves anything below species "
            "level: skani screens out pairs whose putative ANI is under 80% and is accurate "
            "only at ANI ≥ ~82%, so a blank cell means 'more distant than skani measures' "
            "and says nothing about how distant.",
            "This runs at c = 70, the paper's middle preset for genomes with ANI ≤95 or "
            "N50 ≤10 kb, rather than skani's own default of 125, which is tuned for "
            "complete similar genomes. Lowering c improves both ANI and aligned-fraction "
            "accuracy at the cost of runtime and index size. For very fragmented input the "
            "authors recommend c = 30; for a set of complete isolates, `--set skani-c=125` "
            "is faster and loses nothing.",
            "The 95% species figure is a convention the paper cites rather than validates, "
            "and skani's debiasing is applied only above 90% putative ANI, so a pair landing "
            "at 94.8 or 95.2 should not settle a species assignment on this table alone "
            "(methodological caution beyond what the paper claims).",
        ),
        citation=SKANI,
    ),

    "panaroo": Guidance(
        blurb="Sorts every predicted gene into clusters and reports which are in all of "
              "the genomes, which in some, and which in only one. It answers what gene "
              "content these genomes share, while actively trying to undo the annotation "
              "errors that otherwise make that answer wrong.",
        method="Genes are clustered with CD-HIT at 98% identity into a graph whose nodes are "
               "orthologue clusters and whose edges join genes that neighbour each other on "
               "a contig. That context is then used to correct annotation error: merging "
               "genes translated in different frames, re-collapsing over-split families at "
               "70% identity, deleting poorly supported degree-1 nodes, and re-searching for "
               "genes the annotator missed. This pipeline runs `--clean-mode strict` with "
               "`-a core`, which writes the core alignment twice: in full, and filtered, "
               "dropping each core gene whose alignment entropy is an outlier by Tukey's "
               "test. Panaroo's documentation calls the filtered one \"recommended for "
               "building core genome phylogenies\", and it is the one snp-dists and "
               "FastTree read.",
        reading=(
            ("The summary line",
             "Gene clusters is the pan genome: everything seen anywhere in this set. "
             "Distinct presence patterns is how many on/off combinations actually occur; "
             "close to 1 means near-identical gene content, close to the ceiling means "
             "presence is scattered rather than tracking a few lineages."),
            ("The presence matrix",
             "One row per genome, each vertical block one pattern, width proportional to how "
             "many clusters share it. The solid block at the far left is the core; ragged "
             "middle blocks are subsets, which often follow phylogeny or a shared plasmid or "
             "prophage; blocks at the far right are genome-specific. A row visibly emptier "
             "than the others usually means a fragmented assembly, not real gene loss. "
             "Hovering a block names the genomes it covers, how many clusters it holds, "
             "and the first few of those that carry a gene name — a block is a whole "
             "pattern rather than a gene, so on a set of a few thousand clusters the core "
             "block alone is most of them, and Panaroo names a cluster only where the "
             "annotations agreed, which on a typical accessory genome is a minority of "
             "them. Blocks narrower than a pixel get no tooltip because nothing can point "
             "at them; the table below covers those by pattern."),
            ("Pangenome partitions",
             "Which table you get depends on how many genomes you ran. From 20 genomes up "
             "you get the conventional Core/Soft core/Shell/Cloud bins. The ≥99% core "
             "cutoff is the paper's convention; the rest are this report's. Below 20 you "
             "get an exact count of clusters against the number of genomes sharing them, "
             "because those bin edges are fractions of N and two of the four cannot be "
             "reached on a small set: a cluster missing from one of N genomes sits at "
             "(N−1)/N, which clears 0.95 only once N ≥ 20, and a cluster in a single genome "
             "sits at 1/N, which falls under 0.15 only once N ≥ 7. Either way, one missed "
             "gene call moves a cluster out of core, so a small core with a fat accessory "
             "is more often an annotation artefact than biology."),
            ("Genes per genome",
             "Genomes of the same species should sit within a few percent of each other. "
             "Markedly below the rest points at an incomplete assembly or missed "
             "annotations; markedly above at contamination or genuinely more plasmids. Check "
             "CheckM2 before concluding anything biological."),
            ("An unexpected shared pattern",
             "The interesting row. Check whether those genomes are also neighbours in the "
             "tree; if they are not, suspect horizontal transfer or a shared mobile element."),
        ),
        files=(
            ("gene_presence_absence.Rtab",
             "Gene clusters by genome, as 1 and 0."),
            ("gene_presence_absence.csv",
             "The same clusters with their annotation, and each genome's locus "
             "tags in place of the 1."),
            ("gene_presence_absence_roary.csv",
             "The same again in Roary's column layout, for tools that read "
             "Roary's output."),
            ("core_gene_alignment_filtered.aln",
             "The concatenated core gene alignment without the genes Panaroo "
             "flags as unreliable. snp-dists and FastTree read this one."),
            ("core_gene_alignment.aln",
             "The core gene alignment before that filter."),
            ("pan_genome_reference.fa",
             "A nucleotide sequence for most gene clusters, named by cluster."),
            ("summary_statistics.txt",
             "How many clusters are core, soft core, shell and cloud."),
            ("final_graph.gml",
             "The pangenome graph."),
        ),
        caveats=(
            "`--clean-mode strict` recursively deletes poorly supported nodes, and the paper "
            "states this \"can occasionally lead to rare plasmids being removed\", so an "
            "absent gene here is not evidence of absence, and this run cannot show that a "
            "strain lacks a rare plasmid.",
            "The paper says Panaroo \"is not recommended for metagenomic datasets\", so a "
            "pangenome built from MAGs inherits both that warning and the MAGs' "
            "incompleteness, which surfaces as an artificially small core.",
            "Core and accessory are defined only against the genomes in this run: adding or "
            "dropping one genome rewrites every partition count, and a handful of isolates "
            "does not estimate a species pangenome.",
            "Annotation error is the thing this tool exists to fix, and the scale is worth "
            "knowing: on 413 near-clonal M. tuberculosis genomes with a maximum pairwise "
            "distance of 9 SNPs, where essentially no accessory genome should exist, other "
            "tools reported 2,584 to 3,670 spurious accessory genes, 59% of the difference "
            "attributable to genes broken across contigs.",
            "Only the ≥99% core threshold comes from the paper; the Soft core, Shell and "
            "Cloud boundaries are this report's own, and are shown only when there are "
            "enough genomes for all four to be reachable.",
        ),
        citation=PANAROO,
        also=(CDHIT, MAFFT),
    ),

    "snp-dists": Guidance(
        blurb="Counts, for every pair of genomes, how many positions differ in the core "
              "gene alignment Panaroo built: the genes shared by nearly all genomes in this "
              "run, minus those whose alignment Panaroo flags as unreliable. Zero means "
              "indistinguishable across that filtered core.",
        method="Panaroo aligns the core clusters, concatenates them and drops the genes whose "
               "alignment entropy is an outlier; snp-dists walks that filtered alignment "
               "column by column and counts, per pair, the columns where the bases "
               "differ. It runs with no options, so the result is raw uncorrected counts: "
               "no evolutionary model, no distance transformation, no normalisation by "
               "alignment length.",
        reading=(
            ("The top-left header cell",
             "Not data. snp-dists writes its own version string into the first header cell "
             "and this report shows the file as it is. The remaining headers and the first "
             "cell of each row are genome names."),
            ("Off-diagonal integers",
             "A raw count of differing alignment columns over the whole concatenated core, "
             "not a percentage and not a per-Mb rate. To compare against anything outside "
             "this run, divide by the alignment length. The same 6,000 differences mean "
             "very different things over a 0.5 Mb core and a 2 Mb core."),
            ("A zero off the diagonal",
             "The two genomes are indistinguishable across the core alignment. That is what "
             "a genome included twice looks like, and also what genuinely identical isolates "
             "look like."),
            ("Its dependence on the section above",
             "The alignment length behind these counts is set by how many genes are core in "
             "this particular sample set. The Panaroo paper shows how far that can move: on "
             "the same Klebsiella pneumoniae genomes Panaroo called 3,372 core genes where "
             "Roary called 1,800. Read these counts together with the partition table."),
        ),
        files=(
            ("snp-dists.tsv",
             "Every pair's SNP count, as a square matrix with the names in the "
             "first row and column."),
        ),
        caveats=(
            "Raw counts with no evolutionary model: no correction for "
            "transition/transversion bias and none for multiple substitutions at one site, "
            "so this is a ballpark similarity measure rather than an evolutionary distance. "
            "snp-dists has no publication, so that is a methodological caveat and not a "
            "documented limitation.",
            "Recombination is not accounted for either. A single imported tract can "
            "contribute hundreds of differences at once, so a large count can mean one "
            "transfer event rather than long independent divergence.",
            "The counts depend entirely on how large the core genome is, which depends on "
            "which genomes are in the run: adding one distant or fragmented assembly shrinks "
            "the shared core for everybody. Values are not comparable between runs with "
            "different inputs.",
            "From CompareM2 3.5.0, counted over Panaroo's filtered core alignment; up to "
            "3.4.0 it was the full one, and a report re-rendered with --report-only over "
            "an older run still shows the full one. On seven Staphylococcus aureus "
            "genomes run through this pipeline on 2026-09-02, the filtered alignment gave "
            "20-60% fewer SNPs per pair; on its four Enterococcus faecium test genomes on "
            "2026-09-24, 68-81% fewer from 13% less alignment, and the closest pair was a "
            "different one. Counts from an older run are not comparable with these.",
            "Only the core is measured, so the entire accessory genome is invisible. Two "
            "genomes can show 0 SNPs and still differ by a plasmid or a resistance "
            "cassette, so check the pangenome matrix and the AMRFinder section before "
            "calling two isolates the same.",
            "Neither paper gives a threshold for 'same strain' or 'same outbreak'. Outbreak "
            "cutoffs are species-specific and come from the epidemiological literature, not "
            "from this pipeline.",
        ),
        citation=SNPDISTS,
        also=(PANAROO,),
    ),

    "fasttree": Guidance(
        blurb="Builds a phylogenetic tree from Panaroo's filtered core-gene alignment, so relatedness "
              "is by descent rather than by overall similarity. It stays fast on large sets "
              "by searching tree space less thoroughly than a full maximum-likelihood "
              "program.",
        method="It starts from a heuristic neighbour-joining tree, improves it with "
               "minimum-evolution subtree-pruning-regrafting, then rearranges under "
               "maximum likelihood using nearest-neighbour interchanges only, never ML SPR "
               "moves, which is why the authors call it approximately-maximum-likelihood. "
               "Rate variation is handled by the CAT approximation, picking one of 20 fixed "
               "rates per site instead of integrating over a gamma distribution.",
        reading=(
            ("Branch length",
             "Expected substitutions per site under GTR+CAT, and approximate: against "
             "branch lengths re-optimised by PhyML under gamma-4 they correlated at r = 0.90 "
             "with an average difference of 13% for lengths between 0.01 and 1.0. Good "
             "enough to see which lineages are long-branched; not a calibrated divergence "
             "estimate."),
            ("Support values, in the newick rather than the figure",
             "A number before the colon at each internal node. It is SH-like local support: "
             "the current split is compared against only its two nearest-neighbour "
             "alternatives, using the Shimodaira-Hasegawa test with 1,000 resamples. It does "
             "not mean what a bootstrap value means."),
            ("The leftmost node",
             "Not a root. FastTree stores the tree with a trifurcation and the paper states "
             "the root placement is not biologically meaningful and does not affect the "
             "likelihood. If you need direction, include an outgroup."),
            ("No scale bar and no node labels in the figure",
             "For exact branch lengths or support values, open the newick file."),
        ),
        files=(
            ("fasttree.newick",
             "The core-genome tree, with a support value at each internal "
             "node."),
        ),
        caveats=(
            "Skipping ML SPR moves costs accuracy: the paper's own benchmark puts FastTree "
            "at 84.3% of true splits against RAxML's 88.4% on 5,000-sequence protein "
            "simulations. A branching order you intend to build an argument on should be "
            "re-checked with a program that does a full search.",
            "Support values are not bootstrap values and the authors write that they \"may "
            "be biased upwards because they do not consider all of\" the alternative "
            "topologies, so a 1.00 here is weaker evidence than a 100% bootstrap. The paper "
            "warns specifically that a well-supported node sitting inside a bush of short "
            "branches is not trustworthy.",
            "Branch lengths come from the CAT approximation, and the paper states that where "
            "accurate branch lengths are essential neither CAT nor gamma-4 is sufficient. "
            "Use them for topology and relative divergence, not as a clock.",
            "The input is a concatenated core-gene alignment, so the tree describes only "
            "shared genes and assumes one history for all of them. Recombination and "
            "horizontal transfer break that assumption and the paper addresses neither "
            "(general caution, not a FastTree finding).",
            "The alignment is Panaroo's filtered one, the file its documentation recommends "
            "for core-genome phylogenies, from CompareM2 3.5.0; up to 3.4.0 it was the full "
            "one, and a report re-rendered with --report-only over an older run still "
            "shows that tree. On seven "
            "Staphylococcus aureus genomes run through this pipeline on 2026-09-02, the "
            "filtered alignment shortened branches by 26-71% and left the topology "
            "unchanged; on its four Enterococcus faecium test genomes on 2026-09-24, by "
            "42-84%, with the one split unchanged. On eight Streptococcus mitis-group "
            "genomes on 2026-10-09 it moved one of five splits, so the topology is not "
            "guaranteed to survive the switch.",
            "Every benchmark in the paper is on protein families or 16S alignments; there is "
            "none on a concatenated bacterial core-gene alignment of the kind used here, and "
            "no stated minimum number of genomes below which the approximations stop being "
            "adequate.",
        ),
        citation=FASTTREE,
        also=(PANAROO,),
    ),

    "carveme": Guidance(
        blurb="Turns each genome's predicted proteins into a genome-scale metabolic model: "
              "a machine-readable network of the reactions that organism can probably run. "
              "It answers what capabilities the annotation implies, not what the organism "
              "does in the lab.",
        method="A manually curated universal bacterial model from BiGG, with 4,383 "
               "reactions and 2,383 metabolites, is the starting point. Your proteins are "
               "aligned with DIAMOND against 30,814 BiGG-derived sequences, alignment "
               "scores become per-reaction confidence scores through "
               "gene-protein-reaction rules, and a "
               "mixed-integer program then 'carves': keep high-scoring reactions, drop "
               "low-scoring ones, enforce connectivity so no dead ends remain.",
        reading=(
            ("Reactions",
             "Counted from every reaction element in the SBML, so transporters, exchange and "
             "spontaneous reactions and the biomass equation are included. The paper's "
             "per-organism figures count only gene-associated reactions, so this number runs "
             "larger. For scale, across 5,587 RefSeq bacterial models the average was 1,308 "
             "reactions, the smallest 238 and the largest 2,472. A few hundred is expected "
             "for a genuinely reduced genome and suspicious for a free-living organism."),
            ("Metabolites",
             "Counted from SBML species elements, which are compartment-specific: the same "
             "compound in cytosol, periplasm and extracellular space counts three times. The "
             "universal model has \"2383 metabolites (representing 1503 unique compounds)\", "
             "so do not compare this against the paper's per-organism figure of 792, which "
             "counts unique compounds."),
            ("Genes",
             "The genes from your annotation that matched a BiGG gene and survived carving. "
             "The 5,587-model average was 691, so this is a small subset of a bacterial CDS "
             "complement; the rest of the genome has no BiGG counterpart and is invisible "
             "to the model."),
            ("Differences between genomes",
             "Annotation and database differences until shown otherwise. The paper says of "
             "its own model-size statistics that \"these numbers are indicative, as they can "
             "be biased or restricted by the quality of the gene annotation and the scope of "
             "the reaction database\". Two strains annotated differently can differ by dozens "
             "of reactions with no biological difference."),
            ("What 'not gap-filled' means for use",
             "The carving problem enforces a minimum growth rate (default 0.1 h⁻¹), so the "
             "model is built to be capable of producing biomass, and in the paper's benchmark "
             "four of five organisms grew on minimal medium from genome data alone with no "
             "gap-filling, and the fifth needed one added reaction. Use these for network-level "
             "comparison and as FBA starting points; do not report a growth rate, auxotrophy "
             "or cross-feeding interaction without first checking the model grows on a "
             "defined medium."),
        ),
        files=(
            ("{sample}.xml",
             "The metabolic model, as SBML."),
            ("{sample}.tsv",
             "The protein matches to BiGG genes that the model was scored "
             "from, as DIAMOND's table. No header row."),
        ),
        caveats=(
            "The authors call these drafts themselves: models \"should still be considered "
            "as drafts subject to further refinement, as they might require "
            "organism-specific curation to reproduce certain phenotypes\".",
            "Coverage is bounded by BiGG. Primary metabolism is \"essentially complete\" "
            "while \"peripheral pathways associated with secondary metabolism contain "
            "multiple gaps\", so a missing secondary-metabolite pathway is not evidence the "
            "organism lacks it.",
            "Transport is the known weak point: the paper attributes poorer "
            "substrate-utilisation performance to \"the lack of annotated transporters\", "
            "which makes uptake, secretion and any cross-feeding claim the least trustworthy "
            "part of these models.",
            "No template flag is passed, so the generic biomass composition is used even for "
            "archaea and Gram-positives, and the archaeal template that \"contains ether "
            "lipids in the cell membrane composition and lacks peptidoglycans\" is not "
            "selected.",
        ),
        citation=CARVEME,
        also=(DIAMOND,),
    ),

    "biosynthesis": Guidance(
        blurb="Reads a high-level phenotype off each metabolic model: of 30 building "
              "blocks (the twenty amino acids, nine vitamins and cofactors, one "
              "quinone), which can this genome build for itself, and which must it "
              "take from its surroundings? A genome that makes everything can live "
              "alone; one that must acquire eleven of them is telling you about a "
              "host, a community or a rich medium.",
        method="Flux balance analysis on the CarveMe model. A drain reaction is added "
               "for each compound and maximised on M9 minimal medium (salts, glucose, "
               "ammonium, phosphate, sulfate, oxygen) with every compound capped at "
               "10 mmol/gDW/h, which is the uptake rate CarveMe's own phenotype-array "
               "protocol specifies. A compound that cannot be reached that way is "
               "tried again on M9 plus every other panel compound, which separates "
               "'no route exists' from 'the route exists but something else on this "
               "list is missing'. The background is never the complete medium: with "
               "every exchange open, one draft appeared able to make asparagine "
               "because it can import the Gly-Asn dipeptide and hydrolyse it, and "
               "salvage is not synthesis.",
        reading=(
            ("De novo",
             "A complete, connected route from the minimal medium. How much weight the "
             "column carries is measured on genomes whose answer is known, carved by "
             "this pipeline from the proteomes CarveMe bundles (measured 2026-11-11, "
             "CarveMe 1.6.6). The E. coli and B. subtilis drafts make 29 of 30, as "
             "does the manually curated E. coli model iML1515, and the miss is "
             "adenosylcobalamin, which is not in the bacterial reaction database "
             "CarveMe carves from, so no draft can make it whatever the genome. "
             "29 is not every prototroph's right answer, though. The P. aeruginosa "
             "and R. solanacearum drafts make 28 and 27, and that is correct: "
             "neither genome annotates a menaquinone pathway, and R. solanacearum "
             "annotates no asparagine synthetase either. Of nine prototroph drafts "
             "carved that day, seven have no false dependency once that is counted "
             "right. S. oneidensis has one, proline. P. putida has seven, every one "
             "traceable to glutamine synthetase, which its genome annotates and its "
             "draft lost."),
            ("Blocked upstream",
             "The pathway to this compound is present, but it cannot run from the "
             "minimal medium because another compound on the panel is unavailable. "
             "This is why a plain producibility scan overstates auxotrophy: without "
             "folate there are no purines, without purines no ATP, and everything "
             "downstream reads as missing. It says why a compound is unreachable and "
             "never whether: a compound reachable from the minimal medium plus one the "
             "genome can already make would be reachable from the minimal medium, so on "
             "that medium these are requirements too. What would unblock them is named beneath the grid, as one set per genome: in all four E. faecium drafts it is the same four compounds — glycine, L-serine, L-threonine and L-methionine — and none of the four is something those models can make. A rescuer never is, since a compound the genome could already make would not leave anything blocked."),
            ("No route",
             "Unreachable even with every other panel compound supplied, so the genome "
             "has to be given it, or something it is made from. The second case is "
             "the usual one for a cofactor. The panel probes the form a pathway ends "
             "at, which no model takes up, so the vitamin it is salvaged from is "
             "never offered. All seven S. aureus drafts return no route to thiamine "
             "diphosphate and NAD, and the two tested make both from thiamine and "
             "nicotinate, just not from scratch. Measured on real drafts this "
             "recovers described requirements: all four E. faecium models also return "
             "no route to leucine, methionine, threonine, tryptophan, valine, "
             "riboflavin and pantothenate. Asparagine needs care. The same seven "
             "S. aureus drafts return no route to free asparagine, which is not a "
             "described requirement of that organism, and yet the call reads the "
             "genome correctly. The S. aureus genomes checked annotate no asparagine "
             "synthetase and do annotate GatCAB, which makes asparaginyl-tRNA "
             "directly, a route the reaction database CarveMe carves from does not "
             "contain. So this one means 'no free asparagine', not 'needs "
             "asparagine' (measured 2026-11-11 on this pipeline's drafts and the "
             "genomes' RefSeq annotation, not a finding of any paper cited here)."),
            ("Not in the model",
             "The compound is not in this network at all, so there is nothing to ask. "
             "Usually the whole pathway was dropped during carving, and it is not "
             "evidence either way about the organism. Adenosylcobalamin is the one "
             "case that is not about carving at all: it is not in the reaction "
             "database CarveMe builds bacterial models from, so no draft can contain "
             "it whatever the genome, and that cell is the same for every organism. "
             "The ceiling is specific to bacterial reconstructions — the compound is "
             "in the archaeal reaction set — so a run carved with "
             "--set carveme--universe=archaea is not subject to it. That is a "
             "statement about the database and not a promise about the model: the one "
             "archaeal draft measured, Methanosarcina barkeri carved from the archaeal "
             "universe, still does not contain it."),
            ("The compound grid",
             "Shaded by dependency, so the dark cells are what a genome has to be given. "
             "A column that is the same in every genome carries no comparative "
             "information and is flagged: in a set of one species that is most of the "
             "panel, and the interesting columns are the ones that differ. Menaquinone-8 "
             "is the worked example: de novo in four S. aureus drafts and unreachable in "
             "every E. faecium one, which is a real lineage difference and not a defect. "
             "Check before reading a uniform column that way, though. Its partner "
             "ubiquinone-8 looked like the same kind of signal and was not — unreachable "
             "in every CarveMe draft measured, including drafts of E. coli and "
             "S. oneidensis, which both use it — and was dropped from the panel on "
             "2026-09-10 for exactly that reason."),
            ("Growth on the reference media",
             "The check CarveMe's own section says to make before reporting anything "
             "quantitative. Eleven real Firmicute drafts fail it: none grows on M9, M9 "
             "anaerobic, LB or LB anaerobic, and every one grows only on the complete "
             "medium. That is a fact about those eleven genomes and not about the "
             "method — a draft of E. coli K-12 carved the same way grows 0.70 h⁻¹ on "
             "M9 and 5.20 on LB. What it does show is why this section reports 30 "
             "compounds instead of one number: a B. subtilis draft answers 29 of the 30 "
             "de novo and still returns exactly zero on all four defined media, because "
             "growth is a single bit that one unreachable metabolite destroys. "
             "`Present` — how many of a medium's compounds the model has an exchange "
             "for — is a check that the medium arrived, not an explanation of a zero: "
             "a R. solanacearum draft and an S. aureus one both carry 51 of LB's 65 and "
             "grow 0.77 and 0.00. What does explain it is the line beneath the table, "
             "which names the biomass precursors a model cannot make on the medium it "
             "came closest on. That is usually one metabolite: an E. faecium draft "
             "reaches 52 of its 53 precursors on LB and fails on menaquinol-8, and an "
             "S. aureus draft on asparagine alone, where both reach only 27 and 49 on "
             "the minimal medium. A model short of one metabolite is a curation away "
             "from growing; one short of a dozen is missing a pathway. Finally, a cell "
             "holding a word rather than a number is the solver's status: the linear "
             "program had no solution to report, which is a different thing from a "
             "growth rate of zero, and on the complete medium it means the model "
             "cannot be solved at all."),
        ),
        files=(
            ("{sample}.tsv",
             "One row per compound: whether the genome can make it, and what "
             "would unblock it if not."),
            ("{sample}.media.tsv",
             "One row per growth medium: how many of its compounds the model "
             "can take up, and the growth it allows."),
        ),
        caveats=(
            "This is a property of the draft model, not of the organism. The CarveMe "
            "authors say their models \"should still be considered as drafts subject to "
            "further refinement, as they might require organism-specific curation to "
            "reproduce certain phenotypes\", and every verdict here inherits that.",
            "A missing route is more likely than a spurious one. Transport is the "
            "weakest part of these models, and the paper attributes poorer "
            "substrate-utilisation performance to \"the lack of annotated "
            "transporters\". A pathway with one unannotated step reads as no route, so "
            "the count of dependencies is an upper bound.",
            "The growth column is not a growth rate to quote. Every compound is capped "
            "at 10 mmol/gDW/h including oxygen, which is the paper's protocol and not a "
            "physiological condition: iML1515 comes out at 0.53 h⁻¹ on M9 glucose that "
            "way, and at 0.88 h⁻¹ with oxygen unconstrained. The complete medium is "
            "further from a rate still. The models' ±1000 flux bounds are read as "
            "unbounded, so the figure there runs higher than a COBRA tool that keeps "
            "them reports: iML1515 gives 30.76 against 20.73. All three figures are "
            "iML1515 through this pipeline's probe, measured on thylakoid 2026-11-11. "
            "Use the column as a feasibility check, which is what it is for.",
            "Nothing here is a habitat prediction. The number of dependencies is a "
            "statement about biosynthetic autonomy, and while host-associated and "
            "community-embedded lineages tend to have more of them, this pipeline does "
            "not test that and a high count is not evidence of where an organism lives "
            "(methodological caution, not a finding of any paper cited here).",
            "Biotin and ubiquinone-8 are deliberately not on the panel. Both were, "
            "until they turned out to be no route in every CarveMe draft measured — 12 "
            "across 8 species, including drafts of four organisms that make biotin and "
            "two that use ubiquinone-8 — and de novo only in a manually curated model. "
            "Both routes are in the reaction database and carving does not keep them, "
            "so the columns were two false dependencies per genome rather than a "
            "signal (measured 2026-09-10 on this pipeline, not a finding of any paper "
            "cited here).",
            "The probe target is the metabolite the cell needs, which is not always the "
            "one on the vitamin bottle: thiamine diphosphate rather than thiamine, "
            "tetrahydrofolate rather than folate, NAD rather than nicotinate. Free "
            "thiamine, folate and lipoate are salvage substrates and not "
            "biosynthetic products, and probing them called E. coli a thiamine "
            "auxotroph. A compound added to this panel needs its BiGG representation "
            "checked the same way.",
        ),
        citation=CARVEME,
        also=(FBA, IML1515),
    ),

    # A view, not a tool: it reads checkm2's and bakta's outputs. Every number
    # below is Bowers 2017's (papers/SUMMARIES.md, *mimag*), CheckM2's already
    # quoted above, or Bakta's source, which the sentence names.
    "mimag": Guidance(
        blurb="Whether each genome meets the MIMAG standard's quality tiers: the "
              "high-, medium- and low-quality drafts that genome reports and "
              "databases ask for. It combines CheckM2's completeness and contamination "
              "with the rRNA and tRNA genes Bakta found, and computes nothing that "
              "those two sections do not already show.",
        method="MIMAG is the Genomic Standards Consortium's reporting standard for "
               "single amplified and metagenome-assembled genomes. A high-quality "
               "draft is >90% complete with <5% contamination, and encodes the 23S, "
               "16S and 5S rRNA genes and tRNAs for at least 18 of the 20 amino "
               "acids. A medium-quality draft is ≥50% complete with <10% "
               "contamination, and a low-quality draft <50% complete with <10% "
               "contamination. Completeness and contamination are CheckM2's "
               "estimates; the rRNA and tRNA genes are read from Bakta's annotation.",
        reading=(
            ("MIMAG tier",
             "high, medium or low-quality draft: the highest tier whose every "
             "condition the genome meets. The completeness bound for high quality is "
             "strict, so a genome at exactly 90.00% is a medium-quality draft; the "
             "medium bound is inclusive, so 50.00% is medium too."),
            ("Short of high quality",
             "Every condition the genome misses for a high-quality draft, each with "
             "the bound it misses, including a completeness or contamination value "
             "from the checkm2 section. Empty for a high-quality draft."),
            ("23S, 16S, 5S",
             "yes: at least one full-length gene. partial: only partial ones, which "
             "do not count; Bakta 1.12 marks a call as partial when it covers 30–80% "
             "of its Rfam model or is cut off by a contig end, and drops one under "
             "30%. absent: neither. One full-length copy is enough, because the "
             "standard asks whether the gene is present, not how many copies."),
            ("tRNA amino acids",
             "How many of the 20 standard amino acids have at least one tRNA gene. "
             "The initiator tRNA counts as methionine and the AUA-reading Ile2 tRNA "
             "as isoleucine. Selenocysteine, undetermined tRNAs and pseudo-tRNAs "
             "count for nothing. A high-quality draft needs 18."),
            ("No tier",
             "Contamination of 10% or more. Every tier in the standard requires "
             "less than 10%, so the genome is in none of them. That is this report's "
             "reading: the paper's \"All other SAGs and MAGs\" sentence could be "
             "taken to make it a low-quality draft."),
        ),
        caveats=(
            "MIMAG is defined for single amplified genomes and MAGs, and the paper "
            "does not address isolates. For an isolate, read the tier as a check on "
            "the assembly rather than on the organism. That reading is this report's, "
            "not the paper's.",
            "The paper states the tRNA criterion twice. Table 1 says \"at least 18 "
            "tRNAs\"; the main text says \"tRNAs for at least 18 of the 20 possible "
            "amino acids\". This table applies the second, the more specific of the "
            "two. Nearly every genome passes the first.",
            "The paper says nothing about partial rRNA genes. This table counts only "
            "full-length ones, following the CheckM2 paper's paraphrase of the "
            "criterion as \"full-length 16S RNA\".",
            "A high-quality draft also has an assembly condition, \"Multiple "
            "fragments where gaps span repetitive regions\", which cannot be checked "
            "from an assembly alone. A high tier here certifies the other conditions "
            "and nothing about the assembly.",
            "rRNA operons are long near-identical repeats, which short-read assemblers "
            "routinely collapse or break, so an isolate can miss high quality over a "
            "23S or 5S that is in the genome but not in the assembly. This is general "
            "methodological caution, not a finding of either paper.",
            "Completeness and contamination are predictions, with mean absolute "
            "errors of 2.1±2.9% and 1.2±1.3 on high-quality genomes in CheckM2's own "
            "benchmark, so genomes just either side of 90% or 5% are not meaningfully "
            "different. The standard defines completeness as a marker-gene ratio, "
            "which CheckM2 estimates by machine learning instead; the CheckM2 paper "
            "bins its own benchmark by these same bands.",
        ),
        citation=BOWERS,
    ),
}


def citations(names: list[str] | tuple[str, ...]) -> list[Citation]:
    """Every distinct paper behind `names`, primary first, in tool order.

    Deduplicated by DOI, because the underlying methods are shared: DIAMOND is
    cited by three tools and Panaroo by three.
    """
    seen: dict[str, Citation] = {}
    for name in names:
        entry = GUIDANCE.get(name)
        if entry is None:
            continue
        for citation in (entry.citation, *entry.also):
            seen.setdefault(citation.doi, citation)
    return list(seen.values())

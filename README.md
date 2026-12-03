# Lineage

**An atlas of genetic ancestry that runs entirely in your browser.** Upload the raw data file from a consumer DNA test
and Lineage places it on three genetic maps of 5,098 present-day people from 206 populations. It finds the closest
populations and splits the ancestry into eight broad groups and five ancient sources. It also paints the chromosomes,
estimates the Neanderthal share and reads a set of traits. The file never leaves your computer.

![The genetic map in Lineage](docs/screenshots/03-map.png)

Every screenshot here shows the synthetic demo genome from [`examples/`](examples/). No real person is behind it.

## What it shows

- **Genetic maps.** World, West Eurasia and North Eurasia (PCA), with 408 ancient people from 29 groups as an extra
  layer.
- **Closest populations.** For each one the page says whether you sit at its centre, inside it, on its edge or apart
  from it.
- **Ancestry shares.** Eight source groups, with 95% intervals and a comparison with reference populations.
- **Ancient sources.** Western and eastern hunter-gatherers, Neolithic Anatolian farmers, the early Caucasus and Iran,
  and the Neolithic Baikal region.
- **Chromosome painting.** European and Siberian stretches along each chromosome, with an estimate of when the
  admixture happened.
- **Neanderthal heritage.** The share of Neanderthal DNA compared with sequenced Europeans, and two known Neanderthal
  variants linked to COVID-19 (the chromosome 3 stretch and OAS1).
- **Genetic tendencies.** 27 traits from the GWAS Catalog, each with a 90% interval. Common-disease scores sit behind a
  separate button.
- **Medicines.** Pharmacogenetics of 10 genes, called only from variants present in the file, also behind a button.
- **Single-variant traits.** Ten of them: lactase persistence, eye colour, earwax type and others.

The page works in English and Russian, in light and dark themes, and at phone width.

## Privacy

The analysis runs in a Web Worker inside the page. Its Content Security Policy allows connections only to its own
origin, and the fonts are self-hosted. There are no analytics. Results can be saved as a JSON file on your own
computer.

Lineage does not compute cancer risks, Alzheimer's disease, psychiatric conditions or carrier status.

## Quick start

Any static web server works:

```
cd app && python3 -m http.server 8197 --bind 127.0.0.1
```

Then open http://127.0.0.1:8197/ and drop a raw data file onto the page. To try it without your own file, load
[`examples/demo-genome.csv.gz`](examples/demo-genome.csv.gz).

## Input data

Lineage reads raw data exports from MyHeritage, FamilyTreeDNA, 23andMe, AncestryDNA and LivingDNA, as they are or
packed in `.zip` or `.gz`. Each line is one SNP: an identifier, the chromosome, the position on GRCh37 and the
genotype on the forward strand. This is the start of the demo file, in the MyHeritage format:

```
# Synthetic demo genome for Lineage, in the MyHeritage raw data format. Not a real person.
RSID,CHROMOSOME,POSITION,RESULT
"rs2710888","1","959842","CC"
"rs7526076","1","998395","CC"
"rs9442372","1","1018704","GG"
"rs4988235","2","136608646","AA"
"rs12913832","15","28365618","AG"
```

23andMe and FamilyTreeDNA use the same columns, separated by tabs or commas. AncestryDNA puts the two alleles in
separate columns. A real chip file has 600,000 to 700,000 lines. The demo file has 45,432: only the SNPs the page
reads.

### The demo genome

`pipeline/demo_genome.py` draws the demo genome from public allele frequencies, not from anyone's file:

- **Ancestry SNPs.** The two copies of the genome are a mosaic of East European pieces (Lithuanian, Belarusian and
  Ukrainian) and Nganasan pieces, in an 85 : 15 ratio. The mixture happened 30 generations ago, under the
  single-pulse model used to validate the chromosome painting.
- **Trait, score and medicine SNPs.** European frequencies from 1000 Genomes.
- **Neanderthal sites.** The average European rate of Neanderthal alleles.

This is what the page shows for it:

- **Map.** The demo person is closest to northern Russians from the Arkhangelsk region and to Mishar Tatars. The page
  still places them apart from every population, because the reference has no such mixture.
- **Ancestry shares.** Northern Europe 71%, Siberia 18%.
- **Chromosome painting.** A Siberian share of 15% and 134 stretches. The model recovers the 30 generations exactly.
  The page then divides the time by 1.5 and reports about 600 years instead of about 870, because that correction
  was fitted on mosaics built from real genomes, where the raw estimate runs high. Genotypes drawn independently from
  frequencies do not inflate the estimate, so here the correction overshoots.

To rebuild the file you need the AADR SNP lists and the Ensembl caches in `data/ref/` (see below):

```
python3 -I pipeline/demo_genome.py --model app/model --out examples/demo-genome.csv.gz
```

## Gallery

<table>
<tr>
<td width="50%"><img src="docs/screenshots/01-upload.png" alt="Upload"><br>Upload. The file stays in the browser.</td>
<td width="50%"><img src="docs/screenshots/04-shares.png" alt="Ancestry shares"><br>Eight ancestry groups, compared with reference populations.</td>
</tr>
<tr>
<td><img src="docs/screenshots/05-ancient.png" alt="Ancient sources"><br>Ancient sources: hunter-gatherers, farmers, the Caucasus and Iran, Baikal.</td>
<td><img src="docs/screenshots/06-painting.png" alt="Chromosome painting"><br>Chromosome painting with the time of admixture.</td>
</tr>
<tr>
<td><img src="docs/screenshots/07-neanderthal.png" alt="Neanderthal heritage"><br>Neanderthal share and two known Neanderthal variants.</td>
<td><img src="docs/screenshots/08-tendencies.png" alt="Genetic tendencies"><br>GWAS Catalog scores with 90% intervals; health scores need a click.</td>
</tr>
<tr>
<td><img src="docs/screenshots/09-medicines.png" alt="Medicines"><br>Pharmacogenetics of 10 genes, also behind a button.</td>
<td><img src="docs/screenshots/10-traits.png" alt="Traits"><br>Traits read from single variants.</td>
</tr>
<tr>
<td><img src="docs/screenshots/11-map-dark.png" alt="Dark theme"><br>Dark theme.</td>
<td><img src="docs/screenshots/12-mobile.png" alt="Phone"><br>Phone width, 390 px.</td>
</tr>
</table>

`scripts/screenshots.cjs` (Playwright) takes these from a running page:

```
PLAYWRIGHT=<path to the playwright package> node scripts/screenshots.cjs http://127.0.0.1:8197/ \
    examples/demo-genome.csv.gz docs/screenshots
```

## How it works

1. **Reference.** 5,098 present-day people from 206 populations of AADR v66.p1 (Human Origins and whole genomes),
   without duplicates or outliers. Populations and regions are listed in `pipeline/config.py`.
2. **SNPs.** 42,721 SNPs shared by Human Origins and the Illumina GSA chip. Regions of long-range linkage
   (Price et al. 2008) are removed. The rest is filtered by missingness and allele frequency and pruned to r² < 0.2.
3. **Maps.** Each map is a PCA on a balanced set of at most 20 people per population.
   - **Projection.** An uploaded genome is projected by least squares on its own SNPs, as in smartpca's lsqproject.
   - **Reference people.** They are projected the same way, out of sample, with five-fold cross-fitting and
     Procrustes alignment. Without that their clouds would be wider than the uploaded point: 1.3 to 1.6 times on
     PC2–PC4 of the West Eurasia map.
   - **Uncertainty.** The uncertainty of the point comes from a block jackknife over 50 blocks.
4. **Shares.** Eight sources with fixed allele frequencies, fitted by EM with SQUAREM acceleration. For people who
   belong to a source, its frequencies are recomputed without them. Intervals come from the same jackknife.
5. **Validation.** For every reference person the nearest population centre is found without that person. Averaged
   over populations, it is their own population in 56–60% of cases and their own region in 92–96%. The page shows the
   numbers for each population; they are also in `app/model/report.json`.
6. **Ancient people.** 408 individuals from 29 AADR groups (`pipeline/ancient.py`), projected the same way as the
   uploaded genome. Periods are coloured on a single-hue ordinal scale.
7. **Ancient sources.** The same mixture model with five sources pooled from ancient genomes
   (`pipeline/ancient_components.py`). The shares are also computed for 23 reference populations, so a file is always
   compared with people estimated the same way.
8. **Chromosome painting** (`pipeline/painting.py`). A hidden Markov model on unphased genotypes, as in Ancestry_HMM.
   - **Model.** The hidden state is the number of Siberian copies (0, 1 or 2), under a single admixture pulse with
     share α, t generations ago. The genetic map comes from AADR. The sources are Lithuanians, Belarusians and
     Ukrainians against Nganasans.
   - **Validation.** On synthetic mosaics of real genomes α is recovered accurately and t comes out 1.3 to 2 times too
     high. The page therefore divides the time by 1.5, and its interval covers the spread of that correction.
   - **Background.** Europeans with no Siberian ancestors show about 5% short stretches with an apparent age of 200 to
     340 generations.
   - **Volga–Ural.** Populations of the region come out at 86 to 161 generations, which is the Bronze Age.
9. **Neanderthals** (`pipeline/neanderthal.py`).
   - **Sites.** Derived alleles that at least two of three high-coverage Neanderthals carry in both copies, at most 1%
     frequent in 511 Africans and at least 1% in Europeans: 348 sites on GSA ∩ 1240k.
   - **Comparison.** The share is compared with 155 sequenced Europeans. False copies from chip errors are estimated on
     control sites.
   - **Known variants.** These are read through tag SNPs (r² in 1000 Genomes CEU, from Ensembl).
10. **Tendencies.** For each of the 27 traits one study from the GWAS Catalog is used (`pipeline/gwas_scores.py`).
    - **Hits.** Genome-wide significant hits (p ≤ 5·10⁻⁸) that are on the chip, with the risk allele checked against
      Ensembl. A/T and C/G SNPs are dropped and the strongest hit is kept in each 500 kb window.
    - **Percentiles.** They come from the distribution that 1000 Genomes EUR and FIN frequencies imply. The browser
      matches Python to 1e-7.
    - **Uncertainty.** For one person the percentile depends strongly on the set of variants: a bootstrap over SNPs
      gives a z spread of about 1 whatever their number (compare Ding et al. 2022). The page therefore shows a 90%
      interval (z ± 1.645). It says "above" or "below average" only when the whole interval lies on one side of the
      middle.
11. **Traits.** Alleles on the GRCh37 forward strand, checked against 1000 Genomes frequencies from Ensembl
    (`pipeline/traits.py`).

The share colours were checked with a palette validator in both themes: neighbouring colours stay distinct under
protanopia and deuteranopia (ΔE ≥ 8). Two light colours have contrast below 3:1, so every share also carries a
numeric label.

## Building the model

The model in `app/model/` is already built. To rebuild it you need Python 3 with NumPy, plus the following data
under `data/ref/`:

- **Allen Ancient DNA Resource v66.p1.** The Human Origins set (4 GB) and the 1240k and 2M SNP lists, from Harvard
  Dataverse, doi:10.7910/DVN/FFIDCW.
- **GWAS Catalog.** The full associations file.
- **A raw file from a GSA-based chip** (MyHeritage, for example). Only its SNP positions are read, never its genotypes.

Ensembl's GRCh37 REST API is queried for alleles and frequencies. Only rsIDs are sent.

```
A=data/ref/aadr/v66.p1_HO.aadr.patch.PUB; CHIP=data/raw/MyHeritage_raw_dna_data.csv
python3 -I pipeline/build_model.py --aadr $A --chip $CHIP --out app/model
python3 -I pipeline/ancient.py --aadr $A --model app/model                      # ancient people on the maps
python3 -I pipeline/ancient_components.py --aadr $A --chip $CHIP --model app/model \
    --target $CHIP --out data/derived/ancient_components.json --add-to-model    # ancient sources
python3 -I pipeline/painting.py --aadr $A --chip $CHIP --model app/model \
    --target $CHIP --out data/derived/painting.json --validate --add-to-model   # chromosome painting
python3 -I pipeline/neanderthal.py --aadr data/ref/aadr/v66.p1_1240K.aadr.patch.PUB --target $CHIP \
    --out data/derived/neanderthal.json --export app/model/neanderthal.json     # Neanderthal sites
python3 -I pipeline/traits.py --chip $CHIP --ensembl data/ref/traits/ensembl.json --out app/model/traits.json
python3 -I pipeline/gwas_scores.py --catalog data/ref/gwas/unz/gwas-catalog-download-associations-alt-full.tsv \
    --chip $CHIP --export app/model/scores.json                                 # GWAS Catalog scores
python3 -I pipeline/pgx_app.py --variants data/ref/imputation/pgx_variants.json --out app/model/pgx.json
```

A full build takes about 25 minutes on a laptop, 22 of them for the ancestry shares of the 5,098 reference people.

The browser code is checked against its Python twin on the same file. Projections agree to about 1e-13, shares to
1e-4 or better (EM stopping points differ slightly) and ancient shares to about 1e-8:

```
python3 -I pipeline/analyze.py app/model <raw file> --json data/derived/ancestry_py.json
node pipeline/check_app.mjs app/model <raw file> data/derived/ancestry_py.json
```

## Research scripts

These scripts are not part of the page.

- **Genome-wide imputation:** `pipeline/impute.py`, `pipeline/alleles_ensembl.py` and `pipeline/gwas_imputed.py`.
  - **Panel.** Beagle 5 with the 1000 Genomes phase 3 panel (bref3, 6.8 GB). Java is required.
  - **Alleles.** REF/ALT come from the AADR lists, and from Ensembl GRCh37 for the remaining chip SNPs.
  - **Accuracy.** Beagle uses about 90% of the chip's SNPs. A blind test on 5% of SNPs hidden from it gets 94.6% of
    genotypes right, and 97.6% of the confident calls (GP ≥ 0.9).
  - **Scores.** `gwas_imputed.py` rescores the tendencies with every hit of each study. An imputed SNP counts as an
    ordinary genotype only when GP ≥ 0.95, and the intervals come from a bootstrap over SNPs.
- **Pharmacogenetics with imputation:** `pipeline/pgx.py`.
  - **Imputation.** Beagle 5 imputes over a 3 Mb window around each gene. The panel slices are read remotely through
    tabix, so bcftools is required.
  - **Blind check.** It runs on the variants that the file does contain.
  - **The page.** `pipeline/pgx_app.py` writes the gene definitions for the page, which does not impute.
- **Two-population models:** `pipeline/pairs.py`. Models "population A + X" with the same number of people for every
  X. They are calibrated on real people and on synthetic genomes with one quarter from X.
- **qpAdm:** `pipeline/qpadm.py` and `pipeline/qpadm_diagnose.py`.
  - **Method.** qpAdm with ancient sources on the 1240k panel. Only the needed records of the 7 GB genotype file are
    downloaded, through HTTP range requests.
  - **Not on the page.** For a chip genome the result is unstable. On the same SNPs it falls outside the spread of
    single sequenced genomes of the same population, and its heterozygosity is higher than any of theirs. This looks
    like an incompatibility between chip and sequencing data in f4 statistics, so the method is left out of the page.
- **Quality check:** `scripts/qc.py` prints aggregate numbers for a raw file: call rate, heterozygosity, and agreement
  between two files of the same person.

## Limitations and medical note

- **Ancestry.** The estimates are statistical. A nearest population is a genetic neighbour in the reference, not an
  ethnicity. The results depend on which populations AADR covers and how many people represent them.
- **Painting.** It separates only European from Siberian ancestry. East Slavic and Finno-Ugric stretches are too
  close to tell apart on a chip.
- **Polygenic scores.** They explain a small part of the differences between people, and for one person they are
  uncertain.
- **Pharmacogenetics.** It follows simplified CPIC rules on unphased genotypes and common star alleles only.
- **Rare variants.** Chips read them with errors.

Lineage is for education and curiosity. It is not a diagnostic tool. Nothing on the page is a reason to change
treatment or medication without a clinical test and a doctor.

## Repository layout

```
app/               the page: HTML, CSS, JavaScript, self-hosted fonts and the reference model
pipeline/          model building, the Python twin of the analysis and research scripts
examples/          the synthetic demo genome
docs/screenshots/  screenshots for this README
scripts/           a quality check for raw files and the screenshot script
data/              local only, never committed: raw files, reference data, personal results
```

Genotypes never go into git. `data/` is ignored, and a pre-commit hook rejects files that look like genotype data or
GEDCOM family trees. It lets through only the marked synthetic gzip files in `examples/` and up to 10 format example
rows in this README. Enable it once after cloning:

```
git config core.hooksPath .githooks
```

## Data sources and credits

- **Reference genomes.** Mallick S. et al. The Allen Ancient DNA Resource (AADR): a curated compendium of ancient
  human genomes. *Scientific Data* 11, 182 (2024).
- **Frequencies and the imputation panel.** The 1000 Genomes Project Consortium. A global reference for human genetic
  variation. *Nature* 526, 68–74 (2015).
- **Trait associations.** The NHGRI-EBI GWAS Catalog. Alleles and frequencies come from the Ensembl GRCh37 REST API.
- **Imputation.** Browning B. L., Zhou Y., Browning S. R. A one-penny imputed genome from next-generation reference
  panels. *Am. J. Hum. Genet.* 103, 338–348 (2018).
- **Methods.**
  - Patterson N., Price A. L., Reich D. Population structure and eigenanalysis. *PLoS Genet.* (2006).
  - Price A. L. et al. Long-range LD can confound genome scans in admixed populations. *Am. J. Hum. Genet.* (2008).
  - Varadhan R., Roland C. Simple and globally convergent methods for accelerating the convergence of any EM
    algorithm. *Scand. J. Stat.* (2008).
  - Corbett-Detig R., Nielsen R. A hidden Markov model approach for simultaneously estimating local ancestry and
    admixture time using next generation sequence samples in ad mixed populations. *PLoS Genet.* (2017).
  - Ding Y. et al. Large uncertainty in individual polygenic risk score estimation impacts PRS-based risk
    stratification. *Nat. Genet.* 54, 30–39 (2022).
  - Zeberg H., Pääbo S. The major genetic risk factor for severe COVID-19 is inherited from Neanderthals. *Nature*
    (2020).
  - Zeberg H., Pääbo S. A genomic region associated with protection against severe COVID-19 is inherited from
    Neandertals. *PNAS* (2021).
  - Pharmacogenetic rules follow the CPIC guidelines.
- **Fonts.** Cormorant Garamond, EB Garamond and Inter, under the SIL Open Font License 1.1 (see `app/fonts/`).

## License

The code is released under the MIT License (see [LICENSE](LICENSE)). The reference model in `app/model/` is derived
from the public datasets listed above, and their own terms and citation requests apply. The fonts keep their own
license.

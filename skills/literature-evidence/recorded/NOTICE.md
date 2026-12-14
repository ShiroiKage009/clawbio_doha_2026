# Notice: recorded responses in this folder

The JSON files here are trimmed copies of answers of four public services, kept as the offline
fixture of `literature-evidence` (PLAN.md 9.2, fixture rules; user decisions of 6 December 2026).
Each file holds its request, its capture date (`captured`), what trimming removed (`trimmed`), the
licence status of its service (`licence`) and, where rows are synthetic, a `note`. This file is
written by `tools/litev_record.py` from the recordings; a test compares the two.

## Synthetic rows

Europe PMC's own terms page could not be read (HTTP 403 on 2026-12-06). By the user's decision of
6 December 2026 a Europe PMC record is kept only where the record's `license` field is `cc by`.
Every other record was replaced by a synthetic row with the same keys (199 distinct rows):

- `id` and `pmid`: a made-up nine-digit identifier starting with 99, the same for the same article in
  every answer; no such PMID exists;
- `title` `Synthetic fixture record <identifier>.`, `authorString` `Synthetic A.`, journal `Synthetic fixture journal`,
  publication type `Journal Article`; no abstract, DOI, PMCID or licence;
- `pubYear` as in the record it replaces and `firstPublicationDate` on 1 January of that year, so that
  an answer to a date-range query stays within its range. Nothing else of the record is kept.

A request for the text of a synthetic identifier is answered with a copy of the answer PubTator3 gave
for a PMID it did not hold (HTTP 400); each such file says so in its `note`. The step is
`synthesize_folder` in `tools/litev_record.py`. Answers of the three NCBI services were not changed.

## Europe PMC

- Files: 36. Captured: 2026-12-06, 2026-12-13.
- Licence status: Europe PMC's terms page was not readable (europepmc.org answered HTTP 403 on 2026-12-06). By the user's decision of 6 December 2026 a record is kept only where its own license field is 'cc by'; every other record is a synthetic row in the same layout (NOTICE.md).

## PubTator3

- Files: 35. Captured: 2026-12-06, 2026-12-13.
- Licence status: NCBI public domain notice for the service's own data (https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3/README.txt, read 2026-12-06). Article text belongs to its publisher or authors; it is kept only where Europe PMC's license field for the article is 'cc by', otherwise only the title.

## LitVar2

- Files: 2. Captured: 2026-12-06.
- Licence status: NCBI public domain notice (https://ftp.ncbi.nlm.nih.gov/pub/lu/LitVar/README.txt, read 2026-12-06).

## ClinVar

- Files: 17. Captured: 2026-12-06, 2026-12-13.
- Licence status: NCBI policies, 'Molecular Data Usage': 'NCBI itself places no restrictions on the use or distribution of the data contained therein' (https://www.ncbi.nlm.nih.gov/home/about/policies/, read 2026-12-06).

## Articles whose text is kept (CC BY)

Title and abstract as Europe PMC returned them; for the articles marked *text*, also passages of the
article as PubTator3 exported them. Licence: Creative Commons Attribution (`cc by` in the Europe PMC
record); the text is unchanged apart from trimming.

| PMID | Authors | Title | Journal, year | DOI | Kept |
|---|---|---|---|---|---|
| PMID 1380281 | Luqmani YA, Graham M, Coombes RC. | Expression of basic fibroblast growth factor, FGFR1 and FGFR2 in normal and malignant human breast, and comparison with other normal tissues. | British journal of cancer, 1992 | 10.1038/bjc.1992.256 | abstract, text |
| PMID 7512569 | Chellaiah AT, McEwen DG, Werner S, Xu J, Ornitz DM. | Fibroblast growth factor receptor (FGFR) 3. Alternative splicing in immunoglobulin-like domain III creates a receptor highly specific for acidic FGF/FGF-1. | The Journal of biological chemistry, 1994 | 10.1016/s0021-9258(19)78170-8 | abstract, text |
| PMID 7592624 | Mathieu M, Chatelain E, Ornitz D, Bresnick J, Mason I, Kiefer P, Dickson C. | Receptor binding and mitogenic properties of mouse fibroblast growth factor 3. Modulation of response by heparin. | The Journal of biological chemistry, 1995 | 10.1074/jbc.270.41.24197 | abstract, text |
| PMID 7730327 | Wang F, Kan M, Yan G, Xu J, McKeehan WL. | Alternately spliced NH2-terminal immunoglobulin-like Loop I in the ectodomain of the fibroblast growth factor (FGF) receptor 1 lowers affinity for both heparin and FGF-1. | The Journal of biological chemistry, 1995 | 10.1074/jbc.270.17.10231 | abstract, text |
| PMID 7896824 | Mathieu M, Kiefer P, Mason I, Dickson C. | Fibroblast growth factor (FGF) 3 from Xenopus laevis (XFGF3) binds with high affinity to FGF receptor 2. | The Journal of biological chemistry, 1995 | 10.1074/jbc.270.12.6779 | abstract, text |
| PMID 15190072 | Kaabeche K, Lemonnier J, Le Mée S, Caverzasio J, Marie PJ. | Cbl-mediated degradation of Lyn and Fyn induced by constitutive fibroblast growth factor receptor-2 activation supports osteoblast differentiation. | The Journal of biological chemistry, 2004 | 10.1074/jbc.m402469200 | abstract |
| PMID 15310757 | Tanimoto Y, Yokozeki M, Hiura K, Matsumoto K, Nakanishi H, Matsumoto T, Marie PJ, Moriyama K. | A soluble form of fibroblast growth factor receptor 2 (FGFR2) with S252W mutation acts as an efficient inhibitor for the enhanced osteoblastic differentiation caused by FGFR2 activation in Apert syndrome. | The Journal of biological chemistry, 2004 | 10.1074/jbc.m404824200 | abstract, text |
| PMID 16313680 | Baker MA, Aitken RJ. | Reactive oxygen species in spermatozoa: methods for monitoring and significance for the origins of genetic disease and infertility. | Reproductive biology and endocrinology : RB&E, 2005 | 10.1186/1477-7827-3-67 | abstract |
| PMID 16373332 | McDowell LM, Frazier BA, Studelska DR, Giljum K, Chen J, Liu J, Yu K, Ornitz DM, Zhang L. | Inhibition or activation of Apert syndrome FGFR2 (S252W) signaling by specific glycosaminoglycans. | The Journal of biological chemistry, 2006 | 10.1074/jbc.m512932200 | abstract |
| PMID 17760502 | Qin J, Calabrese P, Tiemann-Boege I, Shinde DN, Yoon SR, Gelfand D, Bauer K, Arnheim N. | The molecular anatomy of spontaneous germline mutations in human testes. | PLoS biology, 2007 | 10.1371/journal.pbio.0050224 | abstract |
| PMID 18076769 | Coussens AK, Wilkinson CR, Hughes IP, Morris CP, van Daal A, Anderson PJ, Powell BC. | Unravelling the molecular control of calvarial suture fusion in children with craniosynostosis. | BMC genomics, 2007 | 10.1186/1471-2164-8-458 | abstract |
| PMID 19117954 | Miraoui H, Oudina K, Petite H, Tanimoto Y, Moriyama K, Marie PJ. | Fibroblast growth factor receptor 2 promotes osteogenic differentiation in mesenchymal cells via ERK1/2 and protein kinase C signaling. | The Journal of biological chemistry, 2009 | 10.1074/jbc.m805432200 | abstract |
| PMID 19593369 | Yoon SR, Qin J, Glaser RL, Jabs EW, Wexler NS, Sokol R, Arnheim N, Calabrese P. | The ups and downs of mutation frequencies during aging can account for the Apert syndrome paternal age effect. | PLoS genetics, 2009 | 10.1371/journal.pgen.1000558 | abstract |
| PMID 19924296 | MacConaill LE, Campbell CD, Kehoe SM, Bass AJ, Hatton C, Niu L, Davis M, Yao K, Hanna M, Mondal C, Luongo L, Emery CM, Baker AC, Philips J, Goff DJ, Fiorentino M, Rubin MA, Polyak K, Chan J, Wang Y, Fletcher JA, Santagata S, Corso G, Roviello F, Shivdasani R, Kieran MW, Ligon KL, Stiles CD, Hahn WC, Meyerson ML, Garraway LA. | Profiling critical cancer gene mutations in clinical tumor samples. | PloS one, 2009 | 10.1371/journal.pone.0007887 | abstract |
| PMID 20108486 | Ciurea AV, Toader C. | Genetics of craniosynostosis: review of the literature. | Journal of medicine and life, 2009 | - | abstract |
| PMID 20175913 | Wang Y, Sun M, Uhlhorn VL, Zhou X, Peter I, Martinez-Abadias N, Hill CA, Percival CJ, Richtsmeier JT, Huso DL, Jabs EW. | Activation of p38 MAPK pathway in the skull abnormalities of Apert syndrome Fgfr2(+P253R) mice. | BMC developmental biology, 2010 | 10.1186/1471-213x-10-22 | abstract, text |
| PMID 21533266 | Karinen S, Heikkinen T, Nevanlinna H, Hautaniemi S. | Data integration workflow for search of disease driving genes and genetic variants. | PloS one, 2011 | 10.1371/journal.pone.0018636 | abstract |
| PMID 21943124 | Fenwick AL, Bowdin SC, Klatt RE, Wilkie AO. | A deletion of FGFR2 creating a chimeric IIIb/IIIc exon in a child with Apert syndrome. | BMC medical genetics, 2011 | 10.1186/1471-2350-12-122 | abstract |
| PMID 22028906 | Stamper BD, Park SS, Beyer RP, Bammler TK, Farin FM, Mecham B, Cunningham ML. | Differential expression of extracellular matrix-mediated pathways in single-suture craniosynostosis. | PloS one, 2011 | 10.1371/journal.pone.0026557 | abstract |
| PMID 22053191 | Martínez-Abadías N, Heuzé Y, Wang Y, Jabs EW, Aldridge K, Richtsmeier JT. | FGF/FGFR signaling coordinates skull development by modulating magnitude of morphological integration: evidence from Apert syndrome mouse models. | PloS one, 2011 | 10.1371/journal.pone.0026425 | abstract |
| PMID 22171155 | Osborne RJ, Kurinczuk JJ, Ragge NK. | Parent-of-origin effects in SOX2 anophthalmia syndrome. | Molecular vision, 2011 | - | abstract |
| PMID 22359510 | Choi SK, Yoon SR, Calabrese P, Arnheim N. | Positive selection for new disease mutations in the human germline: evidence from the heritable cancer syndrome multiple endocrine neoplasia type 2B. | PLoS genetics, 2012 | 10.1371/journal.pgen.1002420 | abstract |
| PMID 22383975 | Byron SA, Gartside M, Powell MA, Wellens CL, Gao F, Mutch DG, Goodfellow PJ, Pollock PM. | FGFR2 point mutations in 466 endometrioid endometrial tumors: relationship with MSI, KRAS, PIK3CA, CTNNB1 mutations and clinicopathological features. | PloS one, 2012 | 10.1371/journal.pone.0030801 | abstract |
| PMID 22558232 | Krejci P, Aklian A, Kaucka M, Sevcikova E, Prochazkova J, Masek JK, Mikolka P, Pospisilova T, Spoustova T, Weis M, Paznekas WA, Wolf JH, Gutkind JS, Wilcox WR, Kozubik A, Jabs EW, Bryja V, Salazar L, Vesela I, Balek L. | Receptor tyrosine kinases activate canonical WNT/β-catenin signaling via MAP kinase/LRP6 pathway and direct β-catenin phosphorylation. | PloS one, 2012 | 10.1371/journal.pone.0035826 | abstract |
| PMID 22701813 | Matsuda Y, Ueda J, Ishiwata T. | Fibroblast growth factor receptor 2: expression, roles, and potential as a novel molecular target for colorectal cancer. | Pathology research international, 2012 | 10.1155/2012/574768 | abstract |
| PMID 22879958 | Lim J, Maher GJ, Turner GD, Dudka-Ruszkowska W, Taylor S, Rajpert-De Meyts E, Goriely A, Wilkie AO. | Selfish spermatogonial selection: evidence from an immunohistochemical screen in testes of elderly men. | PloS one, 2012 | 10.1371/journal.pone.0042382 | abstract |
| PMID 22937127 | Pallu S, Rochefort GY, Jaffre C, Refregiers M, Maurel DB, Benaitreau D, Lespessailles E, Jamme F, Chappard C, Benhamou CL. | Synchrotron ultraviolet microspectroscopy on rat cortical bone: involvement of tyrosine and tryptophan in the osteocyte and its environment. | PloS one, 2012 | 10.1371/journal.pone.0043930 | abstract |
| PMID 23244462 | Clarke AJ, Cooper DN, Krawczak M, Tyler-Smith C, Wallace HM, Wilkie AO, Raymond FL, Chadwick R, Craddock N, John R, Gallacher J, Chiano M. | 'Sifting the significance from the data' - the impact of high-throughput genomic technologies on human genetics and health care. | Human genomics, 2012 | 10.1186/1479-7364-6-11 | abstract |
| PMID 23300780 | Krakstad C, Birkeland E, Seidel D, Kusonmano K, Petersen K, Mjøs S, Hoivik EA, Wik E, Halle MK, Øyan AM, Kalland KH, Werner HM, Trovik J, Salvesen H. | High-throughput mutation profiling of primary and metastatic endometrial cancers identifies KRAS, FGFR2 and PIK3CA to be frequently mutated. | PloS one, 2012 | 10.1371/journal.pone.0052795 | abstract |
| PMID 23593218 | Yeh E, Fanganiello RD, Sunaga DY, Zhou X, Holmes G, Rocha KM, Alonso N, Matushita H, Wang Y, Jabs EW, Passos-Bueno MR. | Novel molecular pathways elicited by mutant FGFR2 may account for brain abnormalities in Apert syndrome. | PloS one, 2013 | 10.1371/journal.pone.0060439 | abstract, text |
| PMID 23740942 | Shinde DN, Elmer DP, Calabrese P, Boulanger J, Arnheim N, Tiemann-Boege I. | New evidence for positive selection helps explain the paternal age effect observed in achondroplasia. | Human molecular genetics, 2013 | 10.1093/hmg/ddt260 | abstract |
| PMID 23762837 | Liu J, Kwon TG, Nam HK, Hatch NE. | Craniosynostosis-associated Fgfr2(C342Y) mutant bone marrow stromal cells exhibit cell autonomous abnormalities in osteoblast differentiation and bone formation. | BioMed research international, 2013 | 10.1155/2013/292506 | abstract |
| PMID 23819521 | Gnad F, Baucom A, Mukhyala K, Manning G, Zhang Z. | Assessment of computational methods for predicting the effects of missense mutations in human cancers. | BMC genomics, 2013 | 10.1186/1471-2164-14-s3-s7 | abstract |
| PMID 23900974 | Tiong KH, Mah LY, Leong CO. | Functional roles of fibroblast growth factor receptors (FGFRs) signaling in human cancers. | Apoptosis : an international journal on programmed cell death, 2013 | 10.1007/s10495-013-0886-7 | abstract |
| PMID 24192036 | Vin H, Ojeda SS, Ching G, Leung ML, Chitsazzadeh V, Dwyer DW, Adelmann CH, Restrepo M, Richards KN, Stewart LR, Du L, Ferguson SB, Chakravarti D, Ehrenreiter K, Baccarini M, Ruggieri R, Curry JL, Kim KB, Ciurea AM, Duvic M, Prieto VG, Ullrich SE, Dalby KN, Flores ER, Tsai KY. | BRAF inhibitors suppress apoptosis through off-target inhibition of JNK signaling. | eLife, 2013 | 10.7554/elife.00969 | abstract |
| PMID 24213504 | Milacic M, Haw R, Rothfels K, Wu G, Croft D, Hermjakob H, D'Eustachio P, Stein L. | Annotating cancer variants and anti-cancer therapeutics in reactome. | Cancers, 2012 | 10.3390/cancers4041180 | abstract |
| PMID 24489893 | Chen P, Zhang L, Weng T, Zhang S, Sun S, Chang M, Li Y, Zhang B, Zhang L. | A Ser252Trp mutation in fibroblast growth factor receptor 2 (FGFR2) mimicking human Apert syndrome reveals an essential role for FGF signaling in the regulation of endochondral bone formation. | PloS one, 2014 | 10.1371/journal.pone.0087311 | abstract |
| PMID 24580805 | Motch Perrine SM, Cole TM, Martínez-Abadías N, Aldridge K, Jabs EW, Richtsmeier JT. | Craniofacial divergence by distinct prenatal growth patterns in Fgfr2 mutant mice. | BMC developmental biology, 2014 | 10.1186/1471-213x-14-8 | abstract, text |
| PMID 24711160 | Salgia R. | Fibroblast growth factor signaling and inhibition in non-small cell lung cancer and their role in squamous cell tumors. | Cancer medicine, 2014 | 10.1002/cam4.238 | abstract |
| PMID 25003957 | Yokota M, Kobayashi Y, Morita J, Suzuki H, Hashimoto Y, Sasaki Y, Akiyoshi K, Moriyama K. | Therapeutic effect of nanogel-based delivery of soluble FGFR2 with S252W mutation on craniosynostosis. | PloS one, 2014 | 10.1371/journal.pone.0101693 | abstract |
| PMID 25206089 | Dixit S, Singh A, Gs M, S Desai R, Jaju P. | Apert's Syndrome: Report of a New Case and its Management. | International journal of clinical pediatric dentistry, 2008 | 10.5005/jp-journals-10005-1009 | abstract |
| PMID 25206244 | Kumar GR, Jyothsna M, Ahmed SB, Sree Lakshmi KR. | Apert's Syndrome. | International journal of clinical pediatric dentistry, 2014 | 10.5005/jp-journals-10005-1239 | abstract |
| PMID 25372287 | Kim S, Lee J, Hong ME, Do IG, Kang SY, Ha SY, Kim ST, Park SH, Kang WK, Choi MG, Lee JH, Sohn TS, Bae JM, Kim S, Kim DH, Kim KM. | High-throughput sequencing and copy number variation detection using formalin fixed embedded tissue in metastatic gastric cancer. | PloS one, 2014 | 10.1371/journal.pone.0111693 | abstract |
| PMID 25523272 | Tone AA, McConechy MK, Yang W, Ding J, Yip S, Kong E, Wong KK, Gershenson DM, Mackay H, Shah S, Gilks B, Tinker AV, Clarke B, McAlpine JN, Huntsman D. | Intratumoral heterogeneity in a minority of ovarian low-grade serous carcinomas. | BMC cancer, 2014 | 10.1186/1471-2407-14-982 | abstract |
| PMID 25693202 | Zhang L, Chen P, Chen L, Weng T, Zhang S, Zhou X, Zhang B, Liu L. | Inhibited Wnt signaling causes age-dependent abnormalities in the bone matrix mineralization in the Apert syndrome FGFR2(S252W/+) mice. | PloS one, 2015 | 10.1371/journal.pone.0112716 | abstract |
| PMID 25794154 | Yang F, Petsalaki E, Rolland T, Hill DE, Vidal M, Roth FP. | Protein domain-level landscape of cancer-type-specific somatic mutations. | PLoS computational biology, 2015 | 10.1371/journal.pcbi.1004147 | abstract |
| PMID 25873956 | Takei Y, Minamizaki T, Yoshiko Y. | Functional diversity of fibroblast growth factors in bone formation. | International journal of endocrinology, 2015 | 10.1155/2015/729352 | abstract |
| PMID 25986173 | Mackenzie R, Kommoss S, Winterhoff BJ, Kipp BR, Garcia JJ, Voss J, Halling K, Karnezis A, Senz J, Yang W, Prigge ES, Reuschenbach M, Doeberitz MV, Gilks BC, Huntsman DG, Bakkum-Gamez J, McAlpine JN, Anglesio MS. | Targeted deep sequencing of mucinous ovarian tumors reveals multiple overlapping RAS-pathway activating mutations in borderline and cancerous neoplasms. | BMC cancer, 2015 | 10.1186/s12885-015-1421-8 | abstract |
| PMID 25987937 | Potter AB, Rhodes JL, Vega RA, Ridder T, Shiang R. | Gene expression changes between patent and fused cranial sutures in a nonsyndromic craniosynostosis population. | Eplasty, 2015 | - | abstract |
| PMID 26009992 | Park K, Choi MK, Jung HH, Do IG, Lee KH, Ahn T, Kil WH, Kim SW, Lee JE, Nam SJ, Kim DH, Ahn JS, Im YH, Park YH. | Molecular characterization of patients with pathologic complete response or early failure after neoadjuvant chemotherapy for locally advanced breast cancer using next generation sequencing and nCounter assay. | Oncotarget, 2015 | 10.18632/oncotarget.4119 | abstract |
| PMID 26110843 | Gnad F, Doll S, Manning G, Arnott D, Zhang Z. | Bioinformatics analysis of thousands of TCGA tumors to determine the involvement of epigenetic regulators in human cancer. | BMC genomics, 2015 | 10.1186/1471-2164-16-s8-s5 | abstract |
| PMID 26224133 | Helsten T, Schwaederle M, Kurzrock R. | Fibroblast growth factor receptor signaling in hereditary and neoplastic disease: biologic and clinical implications. | Cancer metastasis reviews, 2015 | 10.1007/s10555-015-9579-8 | abstract |
| PMID 26296973 | Lee JY, Kim SY, Park C, Kim NK, Jang J, Park K, Yi JH, Hong M, Ahn T, Rath O, Schueler J, Kim ST, Do IG, Lee S, Park SH, Ji YI, Kim D, Park JO, Park YS, Kang WK, Kim KM, Park WY, Lim HY, Lee J. | Patient-derived cell models as preclinical tools for genome-directed targeted therapy. | Oncotarget, 2015 | 10.18632/oncotarget.4627 | abstract |
| PMID 26380986 | Polla DL, Cardoso MT, Silva MC, Cardoso IC, Medina CT, Araujo R, Fernandes CC, Reis AM, de Andrade RV, Pereira RW, Pogue R. | Use of Targeted Exome Sequencing for Molecular Diagnosis of Skeletal Disorders. | PloS one, 2015 | 10.1371/journal.pone.0138314 | abstract |
| PMID 26436102 | Cox TC. | Utility and limitations of animal models for the functional validation of human sequence variants. | Molecular genetics & genomic medicine, 2015 | 10.1002/mgg3.167 | abstract |
| PMID 26527317 | Lee JY, Park K, Lim SH, Kim HS, Yoo KH, Jung KS, Song HN, Hong M, Do IG, Ahn T, Lee SK, Bae SY, Kim SW, Lee JE, Nam SJ, Kim DH, Jung HH, Kim JY, Ahn JS, Im YH, Park YH. | Mutational profiling of brain metastasis from breast cancer: matched pair analysis of targeted sequencing between brain metastasis and primary breast cancer. | Oncotarget, 2015 | 10.18632/oncotarget.6192 | abstract |
| PMID 26600631 | Torres L, Hernández G, Barrera A, Ospina S, Prada R. | Molecular analysis of exons 8, 9 and 10 of the fibroblast growth factor receptor 2 (FGFR2) gene in two families with index cases of Apert Syndrome. | Colombia medica (Cali, Colombia), 2015 | 10.25100/cm.v46i3.1868 | abstract |
| PMID 26689913 | Lu C, Xie M, Wendl MC, Wang J, McLellan MD, Leiserson MD, Huang KL, Wyczalkowski MA, Jayasinghe R, Banerjee T, Ning J, Tripathi P, Zhang Q, Niu B, Ye K, Schmidt HK, Fulton RS, McMichael JF, Batra P, Kandoth C, Bharadwaj M, Koboldt DC, Miller CA, Kanchi KL, Eldred JM, Larson DE, Welch JS, You M, Ozenberger BA, Govindan R, Walter MJ, Ellis MJ, Mardis ER, Graubert TA, Dipersio JF, Ley TJ, Wilson RK, Goodfellow PJ, Raphael BJ, Chen F, Johnson KJ, Parvin JD, Ding L. | Patterns and functional implications of rare germline variants across 12 cancer types. | Nature communications, 2015 | 10.1038/ncomms10086 | abstract |
| PMID 26934580 | Darbro BW, Singh R, Zimmerman MB, Mahajan VB, Bassuk AG. | Autism Linked to Increased Oncogene Mutations but Decreased Cancer Rate. | PloS one, 2016 | 10.1371/journal.pone.0149041 | abstract |
| PMID 26986070 | Molnár J, Szakács G, Tusnády GE. | Characterization of Disease-Associated Mutations in Human Transmembrane Proteins. | PloS one, 2016 | 10.1371/journal.pone.0151760 | abstract |
| PMID 32879300 | Xie Y, Su N, Yang J, Tan Q, Huang S, Jin M, Ni Z, Zhang B, Zhang D, Luo F, Chen H, Sun X, Feng JQ, Qi H, Chen L. | FGF/FGFR signaling in health and disease. | Signal transduction and targeted therapy, 2020 | 10.1038/s41392-020-00222-7 | abstract |
| PMID 33937142 | Alghamdi M, Alhumsi TR, Altweijri I, Alkhamis WH, Barasain O, Cardona-Londoño KJ, Ramakrishnan R, Guzmán-Vega FJ, Arold ST, Ali G, Adly N, Ali H, Basudan A, Bakhrebah MA. | Clinical and Genetic Characterization of Craniosynostosis in Saudi Arabia. | Frontiers in pediatrics, 2021 | 10.3389/fped.2021.582816 | abstract |
| PMID 35549993 | Cassim A, Hettiarachchi D, Dissanayake VHW. | Genetic determinants of syndactyly: perspectives on pathogenesis and diagnosis. | Orphanet journal of rare diseases, 2022 | 10.1186/s13023-022-02339-0 | abstract |
| PMID 35885943 | Lo Vecchio F, Tabolacci E, Nobile V, Pomponi MG, Pietrobono R, Neri G, Amenta S, Candida E, Grippaudo C, Lo Cascio E, Vita A, Tiberio F, Arcovito A, Lattanzi W, Genuardi M, Chiurazzi P. | Mother and Daughter Carrying of the Same Pathogenic Variant in FGFR2 with Discordant Phenotype. | Genes, 2022 | 10.3390/genes13071161 | abstract, text |
| PMID 36231091 | Wang Y, Liu Y, Chen H, Liu X, Zhang Y, Wang Y, Gu Y. | FGFR2 Mutation p.Cys342Arg Enhances Mitochondrial Metabolism-Mediated Osteogenesis via FGF/FGFR-AMPK-Erk1/2 Axis in Crouzon Syndrome. | Cells, 2022 | 10.3390/cells11193129 | abstract |
| PMID 36457643 | Sarda P, Vagha K, Kenjale S, Singh K, Wazurkar A, Ganvir SP, Huse S, Ghulaxe Y. | A Case Report on Copper Beaten Skull Appearance: A Forgotten Entity. | Cureus, 2022 | 10.7759/cureus.30760 | abstract |
| PMID 37165329 | Chen ZY, Li WY, Xu WL, Gao YY, Liu Z, Li Q, Yu B, Dai L. | The changing epidemiology of syndactyly in Chinese newborns: a nationwide surveillance-based study. | BMC pregnancy and childbirth, 2023 | 10.1186/s12884-023-05660-z | abstract |
| PMID 37325554 | Zhao X, Erhardt S, Sung K, Wang J. | FGF signaling in cranial suture development and related diseases. | Frontiers in cell and developmental biology, 2023 | 10.3389/fcell.2023.1112890 | abstract |
| PMID 38021759 | Kumari K, Saleh I, Taslim S, Ahmad S, Hussain I, Munir Z, Javed T, Virk MFI, Javed S, Bisharat P, Ur Rehman U. | Unraveling the Complexity of Apert Syndrome: Genetics, Clinical Insights, and Future Frontiers. | Cureus, 2023 | 10.7759/cureus.47281 | abstract, text |
| PMID 39061616 | Varlas VN, Epistatu D, Varlas RG. | Emphasis on Early Prenatal Diagnosis and Perinatal Outcomes Analysis of Apert Syndrome. | Diagnostics (Basel, Switzerland), 2024 | 10.3390/diagnostics14141480 | abstract |
| PMID 40843798 | Saponaro G, De Paolis E, Todaro M, Azzuni F, Gasparini G, Bosso A, Ascani G, Minucci A, Moro A. | Pilomatricoma in Syndromic Contexts: A Literature Review and a Report of a Case in Apert Syndrome. | Dermatopathology (Basel, Switzerland), 2025 | 10.3390/dermatopathology12030024 | abstract, text |
| PMID 41268110 | Li H, Shen J, Tang M, Wan S, Zhang S. | From FGFR2 mutations to precision management: a review of prenatal diagnosis and multidisciplinary interventions in apert syndrome. | Frontiers in pediatrics, 2025 | 10.3389/fped.2025.1658654 | abstract, text |
| PMID 41893374 | Oreščanin L, Biloglav Z, Škrlec I. | Early Motor Development and Rehabilitation Outcomes in Apert Syndrome: Gross Motor Function Measures-Case Report. | Pathophysiology : the official journal of the International Society for Pathophysiology, 2026 | 10.3390/pathophysiology33010023 | abstract |
| PMID 42480814 | Lekiashvili N, Dinh TK, Olkus A, Wu YL, Liu CS, Komkova D, Stenzinger A, Hartmann FJ, Longerich T, Dill MT. | FGFR2 fusion-driven cholangiocarcinoma is characterized by a distinct neutrophil-enriched tumor microenvironment in a syngeneic murine model. | JHEP reports : innovation in hepatology, 2026 | 10.1016/j.jhepr.2026.101964 | abstract, text |
| PMID 42505695 | Kolomvos NGA, Papadaki T, Venetis G. | Apert Syndrome: Oral, Maxillofacial and Dental Management-A Narrative Clinical Review. | Clinics and practice, 2026 | 10.3390/clinpract16070135 | abstract |
| PMID 42757257 | Chen MX, Jager P, Sawyer A, Stevens HE. | Prenatal stress selectively enhances locomotor hyperactivity in male mice with embryonic loss of Fgfr2 . | Frontiers in psychiatry, 2026 | 10.3389/fpsyt.2026.1820942 | abstract, text |
| PMID 42836417 | Foster FR, Freire A, Rossi AC, Wilson J, Richtsmeier JT, Kawasaki K, Prado FB, Perrine SMM. | Biomechanical strain patterns in Meckel's cartilage underlie mandibular variation in FGFR2 mouse models. | Anatomical record (Hoboken, N.J. : 2007), 2026 | 10.1002/ar.70371 | abstract, text |
| PMID 43017432 | Gowans LJJ, Asante MD, Sabbah DK, Mensah GO, Tsri B, Asamoah CO, Dordor JB, Obiri-Yeboah S, Busch T, Butali A, Donkor P, Cunningham ML. | Spectrum of FGFR2 Mutations and Plausible Phenotypic Modifiers Contributing to the Etiology of Syndromic Craniosynostosis in Sub-Saharan Africans. | International journal of genomics, 2026 | 10.1155/ijog/5753150 | abstract, text |
| PMID 43082702 | Aldaalis A, Chehade G, Durá I, Mahdi A, Aittaleb M, Tissir F. | DIAPH3 Loss Enhances Chemoresistance in MGMT-Methylated Glioblastoma Cells Through FGFR2 Upregulation. | Cells, 2026 | 10.3390/cells15222041 | abstract |

Of every other article PubTator3's export keeps the title only, and its search answers the title,
journal, date and DOI that the service lists.

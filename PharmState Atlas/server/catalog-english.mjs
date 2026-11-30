// Reader-facing descriptions for the frozen R1 Table 1 (S6) catalogue.
// Registry identifiers, study titles from the original publication, and counts come from SQL.
const diseases = {
  pancreatic:'Pancreatic cancer', glioblastoma:'Glioblastoma', ovarian:'Ovarian cancer',
  colorectal:'Colorectal cancer', pancreatobiliary:'Pancreatobiliary cancers'
};
// R1 Table 1 groups studies by the registered cancer, irrespective of biopsy site.
// GSE214295 includes both PDAC and cholangiocarcinoma; its individual PDOs are unresolved.
const tumorSites = {
  pancreatic:{id:'pancreas', label:'Pancreas'},
  colorectal:{id:'colorectum', label:'Colorectum'},
  glioblastoma:{id:'brain', label:'Brain'},
  ovarian:{id:'ovary', label:'Ovary'},
  pancreatobiliary:{id:'pancreatobiliary', label:'Pancreas & biliary tract'}
};
const models = {
  pdo:'Patient-derived organoid', pde:'Patient-derived explant',
  suspension:'Suspension organoid', subset:'Registered subset'
};
const studies = {
  krieger:[
    'Krieger PDAC pilot cohort', 'Single-cell RNA sequencing',
    'PDAC organoids from 12 donors.',
    'Twelve donors contributed pilot signature scores and measured responses to six drugs. Both scoring methods supported irinotecan grouping in 12 donors. The full three-program oxaliplatin analysis included 11 donors with UCell and 12 with Beyondcell. The primary single-agent response comparison included 11 donors.',
    'The 12 PDO lines represent 12 distinct donors in this study.'
  ],
  gse173278:[
    'Glioblastoma tumors and matched explants', 'Single-cell RNA sequencing',
    'Glioblastoma explants from 10 donors across 57 registered units.',
    'First-passage explants from newly diagnosed tumors were the primary condition. Five donors contributed to concordant irinotecan groups. The erlotinib comparison with matched source tumors included four donors with both regions sampled.',
    'The first-passage, newly diagnosed stratum contained 51 culture units. The 57 registered units include other conditions.'
  ],
  gse141946:[
    'Glioblastoma suspension organoids', 'Single-cell RNA sequencing',
    'Eight glioblastoma suspension organoid units from three donors.',
    'Historical screening used the two-week stratum, with one to three donors per comparison.',
    'The primary two-week stratum contained four culture units.'
  ],
  gse202263:[
    'High-grade serous ovarian cancer organoids', 'Single-cell RNA sequencing',
    'Seven high-grade serous ovarian cancer PDO units from five donors.',
    'Three donors were evaluable in the primary expression comparison in the treatment-naïve stratum.',
    'The treatment-naïve stratum contained five culture units, with three donors eligible for the primary expression comparison.'
  ],
  gse120065:[
    'Registered colorectal cancer single-cell subset', 'Single-cell RNA sequencing (TPM)',
    'The registered colorectal cancer subset comprised seven units from four donors.',
    'Scoring is on hold because the inputs are TPM values and each unit has too few cells.',
    'Only the registered subset is counted here. Each unit contains 88 cells and is retained in the eligibility register.'
  ],
  gse185214:[
    'Untreated glioblastoma suspension organoids', 'Single-cell RNA sequencing',
    'Glioblastoma suspension organoids from four donors, comprising 9,504 cells.',
    'Two donors contributed concordant irinotecan groups in the day-zero control condition without CAR-T exposure.',
    'The day-zero controls exclude UP-8167, which also occurs in GSE141946.'
  ],
  gse297148:[
    'HCMI pancreatic adenocarcinoma organoids', 'Single-nucleus RNA sequencing',
    'Pancreatic adenocarcinoma-associated PDOs from four HCMI donors.',
    'Four donors were included in both the concordant irinotecan grouping and the full three-program oxaliplatin comparison.',
    'Three models have a confirmed PDAC diagnosis. HCM-BROD-0110-C25 is classified as adenocarcinoma, not otherwise specified.'
  ],
  gse214295:[
    'Pancreatic and biliary organoids', 'Single-cell RNA sequencing',
    'Pancreatic and biliary PDOs from three donors.',
    'Three donors contributed concordant irinotecan groups. The 158-gene oxaliplatin readout covered three donors, and the full 159-gene readout covered none.',
    'The study included two PDAC donors and one cholangiocarcinoma donor. The histology assigned to each PDO remains unresolved.'
  ],
  gse294559:[
    'Colorectal tumor and adjacent normal organoids', 'Paired RNA and ATAC sequencing in the same nuclei',
    'Paired tumor and adjacent normal colorectal PDOs from nine donors.',
    'Nine tumor donors contributed to the concordant irinotecan grouping, matched gene-set reference and same-nucleus RNA–ATAC comparison.',
    'Nine donors provided paired tumor and adjacent normal material. The concordant groups and same-nucleus comparison in Table 1 use tumor PDOs.'
  ],
  gse296813:[
    'PDAC organoids with paired treatment conditions', 'Single-cell RNA sequencing',
    'PDAC organoids from four donors, each with ICM and DMSO libraries.',
    'Four donors were evaluated with the 158-gene readout grouped by the oxaliplatin signature. Three donors had paired conditions within common support.',
    'Cultures received inflachromene (ICM) or DMSO vehicle. The oxaliplatin signature defined the expression groups.'
  ],
  gse64392:[
    'Utrecht colorectal tumor organoid drug-response cohort', 'Whole-line expression microarray',
    'Independent drug-response cohort with 19 colorectal tumor PDO lines from 18 donors.',
    'Whole-line microarray expression was paired with measured viability AUC for parent irinotecan. All 18 donors were included in held-out validation.',
    'The paired analysis covered 19 tumor PDO lines from 18 donors. Lines from the same donor remained in the same validation fold.'
  ]
};

export function localizeStudy(row) {
  const labels = studies[row.slug];
  const cancer = diseases[row.cancerCode], tissue = tumorSites[row.cancerCode], model = models[row.modelCode];
  if (!labels || !cancer || !tissue || !model) throw new Error('Missing English catalogue description');
  const [title, platform, scope, comparison, context] = labels;
  return {...row, title, platform, scope, comparison, context, cancer, tissue, model};
}

CREATE TABLE IF NOT EXISTS catalog_release (
  release_id VARCHAR(64) CHARACTER SET ascii PRIMARY KEY,
  label VARCHAR(128) NOT NULL,
  manuscript_ref VARCHAR(255) NOT NULL,
  manuscript_sha256 CHAR(64) CHARACTER SET ascii NOT NULL,
  snapshot_sha256 CHAR(64) CHARACTER SET ascii NOT NULL,
  checked_on DATE NOT NULL,
  publication_status ENUM('local_preview', 'public') NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;

CREATE TABLE IF NOT EXISTS catalog_study (
  slug VARCHAR(64) CHARACTER SET ascii NOT NULL,
  study_code VARCHAR(64) CHARACTER SET ascii NOT NULL,
  title_zh VARCHAR(255) NOT NULL,
  title_en VARCHAR(512) NOT NULL,
  cancer_code VARCHAR(40) CHARACTER SET ascii NOT NULL,
  cancer_label VARCHAR(80) NOT NULL,
  model_code VARCHAR(40) CHARACTER SET ascii NOT NULL,
  model_label VARCHAR(80) NOT NULL,
  platform_label VARCHAR(128) NOT NULL,
  registered_donors SMALLINT UNSIGNED NOT NULL,
  registered_units SMALLINT UNSIGNED NULL,
  scope_summary TEXT NOT NULL,
  comparison_summary TEXT NOT NULL,
  context_note TEXT NOT NULL,
  eligibility_code ENUM('scoped', 'hold') NOT NULL,
  source_name VARCHAR(80) NOT NULL,
  source_url VARCHAR(512) NOT NULL,
  source_line SMALLINT UNSIGNED NOT NULL,
  paper_order SMALLINT UNSIGNED NOT NULL,
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  PRIMARY KEY (release_id, slug),
  UNIQUE KEY uq_release_study_code (release_id, study_code),
  CONSTRAINT fk_study_release FOREIGN KEY (release_id) REFERENCES catalog_release(release_id),
  UNIQUE KEY uq_study_paper_order (release_id, paper_order),
  KEY idx_cancer_order (release_id, cancer_code, paper_order),
  KEY idx_model_order (release_id, model_code, paper_order),
  KEY idx_status_order (release_id, eligibility_code, paper_order),
  CHECK (registered_donors > 0 AND paper_order > 0 AND source_line > 0)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;


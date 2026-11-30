CREATE TABLE IF NOT EXISTS evidence_source (
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  source_key VARCHAR(40) CHARACTER SET ascii NOT NULL,
  source_path VARCHAR(512) NOT NULL,
  sha256 CHAR(64) CHARACTER SET ascii NOT NULL,
  row_count INT UNSIGNED NOT NULL,
  PRIMARY KEY (release_id, source_key),
  CONSTRAINT fk_evidence_release FOREIGN KEY (release_id) REFERENCES catalog_release(release_id)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;

CREATE TABLE IF NOT EXISTS evidence_record (
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  source_key VARCHAR(40) CHARACTER SET ascii NOT NULL,
  study_slug VARCHAR(64) CHARACTER SET ascii NOT NULL,
  source_row INT UNSIGNED NOT NULL,
  payload JSON NOT NULL,
  PRIMARY KEY (release_id, source_key, source_row),
  KEY ix_evidence_study (release_id, study_slug, source_key, source_row),
  CONSTRAINT fk_evidence_record_source FOREIGN KEY (release_id, source_key) REFERENCES evidence_source(release_id, source_key),
  CONSTRAINT fk_evidence_record_study FOREIGN KEY (release_id, study_slug) REFERENCES catalog_study(release_id, slug),
  CHECK (source_row > 1)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;

CREATE TABLE IF NOT EXISTS evidence_signature (
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  signature_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  source_key VARCHAR(40) CHARACTER SET ascii NOT NULL DEFAULT 'signature-definitions',
  payload JSON NOT NULL,
  PRIMARY KEY (release_id, signature_id),
  CONSTRAINT fk_evidence_signature_source FOREIGN KEY (release_id, source_key) REFERENCES evidence_source(release_id, source_key),
  CHECK (source_key = 'signature-definitions')
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;

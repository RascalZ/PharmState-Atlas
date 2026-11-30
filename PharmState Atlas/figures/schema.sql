CREATE TABLE IF NOT EXISTS figure_source (
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  panel VARCHAR(2) CHARACTER SET ascii NOT NULL,
  source_path VARCHAR(255) NOT NULL,
  sha256 CHAR(64) CHARACTER SET ascii NOT NULL,
  row_count SMALLINT UNSIGNED NOT NULL,
  PRIMARY KEY (release_id, panel),
  CONSTRAINT fk_figure_source_release FOREIGN KEY (release_id) REFERENCES catalog_release(release_id),
  CHECK (row_count > 0)
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;

CREATE TABLE IF NOT EXISTS figure_record (
  release_id VARCHAR(64) CHARACTER SET ascii NOT NULL,
  panel VARCHAR(2) CHARACTER SET ascii NOT NULL,
  study_slug VARCHAR(64) CHARACTER SET ascii NOT NULL,
  source_row INT UNSIGNED NOT NULL,
  payload MEDIUMTEXT CHARACTER SET utf8mb4 COLLATE utf8mb4_bin NOT NULL,
  PRIMARY KEY (release_id, panel, source_row),
  KEY ix_figure_record_study (release_id, study_slug, panel, source_row),
  CONSTRAINT fk_figure_record_source FOREIGN KEY (release_id, panel) REFERENCES figure_source(release_id, panel),
  CONSTRAINT fk_figure_record_study FOREIGN KEY (release_id, study_slug) REFERENCES catalog_study(release_id, slug),
  CHECK (source_row >= 2),
  CONSTRAINT chk_figure_payload_json CHECK (JSON_VALID(payload))
) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_0900_ai_ci;


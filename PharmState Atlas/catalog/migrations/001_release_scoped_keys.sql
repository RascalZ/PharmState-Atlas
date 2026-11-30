ALTER TABLE catalog_study
  DROP PRIMARY KEY,
  DROP INDEX study_code,
  DROP INDEX idx_cancer_order,
  DROP INDEX idx_model_order,
  DROP INDEX idx_status_order,
  DROP INDEX idx_paper_order,
  ADD PRIMARY KEY (release_id, slug),
  ADD UNIQUE INDEX uq_release_study_code (release_id, study_code),
  ADD INDEX idx_cancer_order (release_id, cancer_code, paper_order),
  ADD INDEX idx_model_order (release_id, model_code, paper_order),
  ADD INDEX idx_status_order (release_id, eligibility_code, paper_order);

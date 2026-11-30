const sourceLabels: Record<string,string> = {
  "PDO_signature_scores.csv": "Krieger · Model signature scores",
  "measured_responses_pilot12.csv": "Krieger · 72-hour response",
  "published_auc_60.csv": "Utrecht · Six-day viability",
};

export function evidenceText(value:string) {
  return sourceLabels[value] ?? value;
}

import tissueSymbols from "./assets/tissue-icons.svg?no-inline";

const symbols: Record<string, string> = {
  brain: "neurology",
  glioblastoma: "neurology",
  pancreas: "pancreas",
  pancreatic: "pancreas",
  ovary: "female-reproductive_system",
  ovarian: "female-reproductive_system",
  colorectum: "colon",
  colorectal: "colon"
};

type TissueIconProps = {
  tissue: string;
  size?: number;
  className?: string;
};

export function TissueIcon({tissue, size = 32, className}: TissueIconProps) {
  const mixed = tissue === "pancreatobiliary" || tissue === "mixed-pancreatobiliary";
  const symbol = symbols[tissue];
  if (!mixed && !symbol) return null;
  return <svg viewBox="0 0 48 48" width={size} height={size} className={className} aria-hidden="true" focusable="false">
    {mixed ? <>
      <use href={tissueSymbols + "#pancreas"} x="-2" y="10" width="32" height="32" />
      <use href={tissueSymbols + "#gallbladder"} x="20" y="4" width="30" height="30" />
    </> : <use href={tissueSymbols + "#" + symbol} width="48" height="48" />}
  </svg>;
}

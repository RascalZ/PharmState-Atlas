import {useId, type KeyboardEvent} from "react";
import artworkCredits from "./assets/anatomy-src/credits.txt?no-inline";
import brainDetail from "./assets/anatomy-src/brain.svg?no-inline";
import pancreasDetail from "./assets/anatomy-src/pancreas.svg?no-inline";
import colorectalDetail from "./assets/anatomy-src/colorectum.svg?no-inline";
import ovarianDetail from "./assets/anatomy-src/ovary.svg?no-inline";
import pancreatobiliaryDetail from "./assets/anatomy-src/pancreatobiliary.svg?no-inline";
import "./anatomy-illustration.css";

type Structure = "brain" | "pancreas" | "colorectum" | "ovary" | "pancreatobiliary";
type Props = {tissue:string; label:string; availableSites:readonly string[]; onPreview:(id:string) => void};

const sites:Record<Structure,{label:string; y:number; frame:string}> = {
  brain: {label:"Brain", y:19, frame:"M49 13V7H55 M69 7H75V13 M75 21V27H69 M55 27H49V21"},
  pancreas: {label:"Pancreas", y:86, frame:"M48 81V77H52 M72 77H76V81 M76 89V93H72 M52 93H48V89"},
  pancreatobiliary: {label:"Pancreatobiliary", y:81, frame:"M45 75V70H50 M72 70H77V75 M77 88V93H72 M50 93H45V88"},
  colorectum: {label:"Colorectum", y:100, frame:"M47 94V89H52 M71 89H76V94 M76 108V113H71 M52 113H47V108"},
  ovary: {label:"Ovary", y:109, frame:"M47 107V103H51 M73 103H77V107 M77 112V116H73 M51 116H47V112"}
};

// Anterior view; the subject's right is on the viewer's left.
const silhouette = "M56.8 34.8 Q57.7 40.3 55.6 42.8 C52.6 45.1 46.8 45 41.1 48.4 Q35.3 52 33.2 60.7 L28.7 78.6 Q26.2 84.6 24.5 91.4 L18.2 112.5 Q17.6 116 15.3 119.7 L10.9 125.4 Q9.9 127.7 12.1 126.9 L15.8 123.4 L13.3 131.1 Q13 133.1 14.8 131.8 L16.7 128.9 Q16.1 132.5 17.4 131.5 Q20.2 128.9 22.1 124.9 Q24.1 121 23.7 116.5 Q27.5 108.2 31.9 99.5 Q35.5 93.1 36.5 86.4 L42 69.6 Q44.6 78.8 46.1 84 Q48.2 91 46.1 97.7 C42.5 107.6 40.6 115 41.9 126.2 Q42.8 143.9 45.9 158.1 Q46.8 164.5 45.5 171.5 C43.7 179.7 43.6 186.9 45.1 194.3 L47.5 213.3 Q48.1 218 46.5 221.2 L42.4 226.2 Q41 228.7 43.7 229.5 Q48.3 230.4 51.8 228.7 Q55.4 226.8 55.1 223 Q54.9 219.1 54.6 215.2 L56.5 196.3 Q59.2 182.4 57.9 171 Q57.2 164.7 58.7 157 Q62 139 61.5 124.4 Q62.1 122.4 62.7 124.4 Q62.2 139 65.5 157 Q67 164.7 66.3 171 Q65 182.4 67.7 196.3 L69.6 215.2 Q69.3 219.1 69.1 223 Q68.8 226.8 72.4 228.7 Q75.9 230.4 80.5 229.5 Q83.2 228.7 81.8 226.2 L77.7 221.2 Q76.1 218 76.7 213.3 L79.1 194.3 C80.6 186.9 80.5 179.7 78.7 171.5 Q77.4 164.5 78.3 158.1 Q81.4 143.9 82.3 126.2 C83.6 115 81.7 107.6 78.1 97.7 Q76 91 78.1 84 Q79.6 78.8 82.2 69.6 L87.7 86.4 Q88.7 93.1 92.3 99.5 Q96.7 108.2 100.5 116.5 Q100.1 121 102.1 124.9 Q104 128.9 106.8 131.5 Q108.1 132.5 107.5 128.9 L109.4 131.8 Q111.2 133.1 110.9 131.1 L108.4 123.4 L112.1 126.9 Q114.3 127.7 113.3 125.4 L108.9 119.7 Q106.6 116 106 112.5 L99.7 91.4 Q98 84.6 95.5 78.6 L91 60.7 Q88.9 52 83.1 48.4 C77.4 45 71.6 45.1 68.6 42.8 Q66.5 40.3 67.4 34.8Z";
const head = "M62 7 C54.5 7 51.4 12.6 52 20 Q50.2 19.7 51.3 24.5 Q51.9 27.3 53.5 27.5 Q54 32.4 57.1 35 Q59.5 37.7 62 38 Q64.5 37.7 66.9 35 Q70 32.4 70.5 27.5 Q72.1 27.3 72.7 24.5 Q73.8 19.7 72 20 C72.6 12.6 69.5 7 62 7Z";

function Body({fill}:{fill:string}) {
  return <g className="anatomy-human" aria-hidden="true" fill={fill}>
    <path d={silhouette}/><path d={head}/>
    <g className="anatomy-human-lines">
      <path d="M47 48 Q55 47 60 51 M77 48 Q69 47 64 51 M42 59 Q41 64 42 69 M82 59 Q83 64 82 69 M49 73 Q54 76 58 76 M75 73 Q70 76 66 76"/>
      <path d="M46 99 Q49 102 52 103 M78 99 Q75 102 72 103 M49 115 Q53 119 55 122 M75 115 Q71 119 69 122 M49 158 Q52 162 55 160 M75 158 Q72 162 69 160 M48 174 Q48 184 50 189 M76 174 Q76 184 74 189 M50 216 L50 222 M74 216 L74 222"/>
      <path d="M56 22 Q57.5 21.5 59 22 M65 22 Q66.5 21.5 68 22 M62 23 L61.3 27.1 L63 27.4 M59.6 31 Q62 31.7 64.3 31"/>
    </g>
  </g>;
}

function OrganMark({site}:{site:Structure}) {
  switch (site) {
    case "brain":
      return <path d="M54 19.5C52.3 16.9 53.4 14.4 54.8 13.8Q54.7 11.4 57.2 11.1Q58.6 9 61.3 10.2Q64.7 8.6 66.2 10.9Q68.8 10.8 69.2 13.2Q72 15.2 69.8 18.9Q68.1 21.3 65.2 20.8Q63.5 22.3 62 20.7Q59.5 22.4 58 20.7Q55.2 21.1 54 19.5ZM62 11.6V18.8"/>;
    case "pancreas":
      return <path d="M52.8 84.4Q55 81.6 58.6 83.1Q62.8 84.6 66.2 82.4L73.5 79.9Q74.6 81 72.1 83.1L66 86.2Q61.9 87.7 58.2 87.2Q57.1 90.7 54.8 89.5Q52.5 88.6 52.8 84.4Z"/>;
    case "pancreatobiliary":
      return <><path d="M48.4 77.6Q49.5 75.5 50.9 75.5Q52.2 75.9 52 77.6Q50.7 81 49 81Q47.5 80.3 48.4 77.6Z"/>
        <path className="anatomy-mark-line" d="M54.1 74.9L55.1 77.4L57 80L57.6 84.1 M57.9 74.5L55.1 77.4 M51 77.9L54 78.2L57 80"/></>;
    case "colorectum":
      return <path className="anatomy-colon-mark" d="M51.2 103.6Q50.3 102.2 51.3 100V94Q51 91.6 54 91.3Q62 94.5 68.5 91.5Q72.5 90.5 72 94.1V101.4Q72 105.2 68.4 105.2Q63.2 104.3 64.6 108Q65.2 109.8 62.2 110.8V112.3"/>;
    case "ovary":
      return <><ellipse cx="52.7" cy="108.7" rx="2.65" ry="1.9" transform="rotate(22 52.7 108.7)"/><ellipse cx="71.3" cy="108.7" rx="2.65" ry="1.9" transform="rotate(-22 71.3 108.7)"/></>;
  }
}

const artwork:Record<Structure,string> = {
  brain:brainDetail, pancreas:pancreasDetail, colorectum:colorectalDetail,
  ovary:ovarianDetail, pancreatobiliary:pancreatobiliaryDetail
};

export function TumorSiteAnatomy({tissue,label,availableSites,onPreview}:Props) {
  const gradient = useId();
  const selected = tissue as Structure;
  const active = sites[selected];
  if (!active) return null;
  const keys = Object.keys(sites) as Structure[];
  function handleKey(event:KeyboardEvent<SVGGElement>,site:Structure) {
    if (event.key === "Enter" || event.key === " ") {
      event.preventDefault();
      onPreview(site);
    }
  }
  return <div className="tumor-site-anatomy" data-tissue={tissue}>
    <svg className="anatomy-plate" viewBox="0 0 408 244" role="group" aria-label={"Anterior anatomical schematic and detail of " + label}>
      <defs><linearGradient id={gradient} x1="0" x2="1" y1=".4" y2=".5" gradientUnits="objectBoundingBox">
        <stop className="anatomy-edge" offset="0%"/><stop className="anatomy-center" offset="44%"/><stop className="anatomy-edge" offset="100%"/>
      </linearGradient></defs>
      <g transform="translate(9 0)">
        <Body fill={"url(#"+gradient+")"}/>
        <path className="anatomy-guide" d={`M78 ${active.y}H97L131 108H150`}/>
        <path className="anatomy-frame" d={active.frame}/>
        {keys.filter(key=>availableSites.includes(key)).map(key =>
          <g key={key} data-site-hotspot={key} className="anatomy-hotspot" data-active={key === selected || (selected === "pancreatobiliary" && key === "pancreas")}
            role="button" tabIndex={0} aria-label={"Preview " + sites[key].label} aria-pressed={key === selected}
            onPointerEnter={event=>{ if(event.pointerType !== "touch") onPreview(key); }}
            onFocus={()=>onPreview(key)} onClick={()=>onPreview(key)} onKeyDown={event=>handleKey(event,key)}>
            <g className="anatomy-hit-area">
              {key === "colorectum" && <rect x="52" y="93" width="20" height="11" stroke="none"/>}
              {key === "ovary" && <rect x="51" y="107" width="22" height="3" stroke="none"/>}
              <OrganMark site={key}/>
            </g>
            <g className="anatomy-mark"><OrganMark site={key}/></g>
          </g>)}
      </g>
      <g className="anatomy-enlargement" data-tissue={tissue} aria-label={label + " detail"}>
        <rect className="anatomy-mount" x="158" y="13" width="245" height="206" rx="5"/>
        <image key={tissue} href={artwork[selected]} x="168" y="23" width="225" height="186" preserveAspectRatio="xMidYMid meet"/>
      </g>
      <text className="anatomy-caption" x="71" y="242" textAnchor="middle">Anterior schematic</text>
      <text className="anatomy-caption" x="281" y="236" textAnchor="middle">{label} detail</text>
    </svg>
    <a className="anatomy-attribution" href={artworkCredits} target="_blank" rel="noreferrer">Organ illustrations by Servier Medical Art</a>
  </div>;
}

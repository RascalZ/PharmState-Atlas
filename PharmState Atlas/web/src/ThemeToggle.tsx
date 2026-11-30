import {useEffect, useState} from "react";
import {Moon, Sun} from "lucide-react";

type Theme = "dark" | "light";
const key = "pharmstate-theme";
function savedTheme(): Theme | null {
  try {
    const value = localStorage.getItem(key);
    if (value === "dark" || value === "light") return value;
  } catch {}
  return null;
}

export default function ThemeToggle() {
  const [theme, setTheme] = useState<Theme>(() => document.documentElement.dataset.theme === "dark" ? "dark" : "light");
  useEffect(() => {
    const system = window.matchMedia("(prefers-color-scheme: dark)");
    function followPreference() {
      setTheme(savedTheme() ?? (system.matches ? "dark" : "light"));
    }
    function onStorage(event: StorageEvent) {
      if (event.key === key || event.key === null) followPreference();
    }
    system.addEventListener("change", followPreference);
    window.addEventListener("storage", onStorage);
    return () => {
      system.removeEventListener("change", followPreference);
      window.removeEventListener("storage", onStorage);
    };
  }, []);
  useEffect(() => {
    const root = document.documentElement;
    root.dataset.theme = theme;
    root.style.colorScheme = theme;
    document.querySelector('meta[name="theme-color"]')?.setAttribute("content", getComputedStyle(root).getPropertyValue("--paper").trim());
  }, [theme]);

  const next:Theme = theme === "dark" ? "light" : "dark";
  const label = "Switch to " + next + " theme";
  return <button className="theme-toggle" type="button" title={label} aria-label={label} onClick={() => {
    try {localStorage.setItem(key, next);} catch {}
    setTheme(next);
  }}>
    {theme === "light" ? <Moon size={17} aria-hidden="true"/> : <Sun size={18} aria-hidden="true"/>}
  </button>;
}

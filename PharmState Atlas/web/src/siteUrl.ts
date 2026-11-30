/// <reference types="vite/client" />

const basePath = import.meta.env.BASE_URL.replace(/\/+$/, "");

export function siteUrl(path: string): string {
  if (!basePath || !path.startsWith("/") || path.startsWith("//")) return path;
  const pathname = path.split(/[?#]/, 1)[0];
  if (pathname === basePath || pathname.startsWith(basePath + "/")) return path;
  return basePath + path;
}

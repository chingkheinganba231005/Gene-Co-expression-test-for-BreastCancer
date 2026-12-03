import react from "@vitejs/plugin-react";
import { createHash } from "node:crypto";
import { readdirSync, readFileSync, statSync, writeFileSync } from "node:fs";
import { join, relative, resolve } from "node:path";
import { defineConfig, type Plugin } from "vite";

const root = __dirname;

/** After the build, write dist/sw.js with the list of every built file (for offline use). */
function offline(): Plugin {
  return {
    name: "model-a-offline",
    apply: "build",
    closeBundle() {
      const dist = resolve(root, "dist");
      const walk = (d: string): string[] => readdirSync(d).flatMap((f) => {
        const p = join(d, f);
        return statSync(p).isDirectory() ? walk(p) : [p];
      });
      const files = walk(dist).map((p) => relative(dist, p).split("\\").join("/")).filter((f) => f !== "sw.js").sort();
      const hash = createHash("sha256");
      files.forEach((f) => hash.update(f).update(readFileSync(join(dist, f))));
      const urls = ["./", ...files.map((f) => "./" + f.replace(/index\.html$/, ""))];
      const sw = readFileSync(resolve(root, "sw-template.js"), "utf8")
        .replace("__VERSION__", hash.digest("hex").slice(0, 12))
        .replace("__FILES__", JSON.stringify([...new Set(urls)]));
      writeFileSync(join(dist, "sw.js"), sw);
    },
  };
}

export default defineConfig({
  base: "./",
  plugins: [react(), offline()],
  build: {
    chunkSizeWarningLimit: 900,
    rollupOptions: {
      input: {
        index: resolve(root, "index.html"),
        desktop: resolve(root, "desktop/index.html"),
        mobile: resolve(root, "mobile/index.html"),
      },
    },
  },
  test: { include: ["src/**/*.test.ts"] },
} as any);

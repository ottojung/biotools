import init, { analyze_fasta } from "./pkg/biotools.js";

self.addEventListener("message", async event => {
  try {
    const { file, alpha } = event.data;
    self.postMessage({ type: "status", message: "Loading the analysis engine…" });
    await init();
    self.postMessage({ type: "status", message: "Reading FASTA…" });
    const input = await file.text();
    self.postMessage({ type: "status", message: "Aligning sequences and calculating p-values…" });
    const csv = analyze_fasta(input, alpha);
    self.postMessage({ type: "complete", csv });
  } catch (error) {
    self.postMessage({ type: "error", message: error instanceof Error ? error.message : String(error) });
  }
});

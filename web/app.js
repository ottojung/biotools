const form = document.querySelector("#analysis-form");
const fileInput = document.querySelector("#fasta-file");
const dropZone = document.querySelector("#drop-zone");
const fileTitle = document.querySelector("#file-title");
const fileDetail = document.querySelector("#file-detail");
const clearButton = document.querySelector("#clear-file");
const alphaInput = document.querySelector("#alpha");
const runButton = document.querySelector("#run-button");
const cancelButton = document.querySelector("#cancel-button");
const statusRegion = document.querySelector("#status-region");
const statusText = document.querySelector("#status-text");
const spinner = document.querySelector("#spinner");
const errorRegion = document.querySelector("#error-text");
const result = document.querySelector("#result");
const resultDetail = document.querySelector("#result-detail");
const download = document.querySelector("#download");

let inputFile = null;
let worker = null;
let generation = 0;
let busy = false;
let downloadURL = null;
let dragDepth = 0;

function formatSize(bytes) {
  if (bytes < 1024) return bytes + " B";
  if (bytes < 1024 * 1024) return (bytes / 1024).toFixed(1) + " KiB";
  return (bytes / (1024 * 1024)).toFixed(1) + " MiB";
}

function showStatus(message, spinning = false) {
  statusText.textContent = message;
  statusRegion.hidden = !message;
  spinner.hidden = !spinning;
}

function showError(message = "") {
  errorRegion.textContent = message;
  errorRegion.hidden = !message;
}

function clearResult() {
  if (downloadURL) URL.revokeObjectURL(downloadURL);
  downloadURL = null;
  download.removeAttribute("href");
  result.hidden = true;
}

function validAlpha() {
  const a = alphaInput.valueAsNumber;
  return Number.isFinite(a) && a > 0 && a <= 1;
}

function updateButtons() {
  runButton.disabled = busy || !inputFile || !validAlpha();
  cancelButton.hidden = !busy;
  alphaInput.disabled = busy;
  runButton.textContent = busy ? "Analyzing…" : "Analyze sequences";
}

function stop() {
  generation++;
  if (worker) worker.terminate();
  worker = null;
  busy = false;
  updateButtons();
}

function setFile(file) {
  stop();
  clearResult();
  showStatus("");
  showError();
  inputFile = file;
  fileTitle.textContent = file ? file.name : "Drop a FASTA file here";
  fileDetail.textContent = file ? formatSize(file.size) : "or browse to select a file";
  dropZone.classList.toggle("has-file", !!file);
  clearButton.hidden = !file;
  updateButtons();
}

fileInput.addEventListener("change", () => {
  if (fileInput.files.length) setFile(fileInput.files[0]);
  fileInput.value = "";
});

clearButton.addEventListener("click", () => {
  fileInput.value = "";
  setFile(null);
  fileInput.focus();
});

dropZone.addEventListener("dragenter", event => {
  if (!Array.from(event.dataTransfer?.types || []).includes("Files")) return;
  event.preventDefault();
  dragDepth++;
  dropZone.classList.add("is-dragging");
});

dropZone.addEventListener("dragover", event => {
  if (!Array.from(event.dataTransfer?.types || []).includes("Files")) return;
  event.preventDefault();
  event.dataTransfer.dropEffect = "copy";
});

dropZone.addEventListener("dragleave", () => {
  dragDepth = Math.max(0, dragDepth - 1);
  if (dragDepth === 0) dropZone.classList.remove("is-dragging");
});

dropZone.addEventListener("drop", event => {
  event.preventDefault();
  dragDepth = 0;
  dropZone.classList.remove("is-dragging");
  const files = event.dataTransfer?.files;
  if (!files?.length) return;
  if (files.length !== 1) {
    showError("Please select one FASTA file at a time.");
    return;
  }
  setFile(files[0]);
});

alphaInput.addEventListener("input", () => {
  clearResult();
  showStatus("");
  showError();
  alphaInput.setCustomValidity(validAlpha() ? "" : "Enter a significance threshold greater than zero and at most one.");
  updateButtons();
});

cancelButton.addEventListener("click", () => {
  stop();
  showStatus("Analysis cancelled.");
});

function errorMessage(error) {
  return error instanceof Error ? error.message : String(error);
}

function complete(csv, file, alpha) {
  const blob = new Blob([csv], {type: "text/csv;charset=utf-8"});
  downloadURL = URL.createObjectURL(blob);
  download.href = downloadURL;
  const basename = file.name.replace(/\.[^.]+$/, "") || "sequences";
  download.download = basename + ".hypermutation.csv";
  resultDetail.textContent = formatSize(blob.size) + " · threshold " + alpha;
  result.hidden = false;
}

form.addEventListener("submit", event => {
  event.preventDefault();
  if (busy || !inputFile || !validAlpha()) return;
  clearResult();
  showError();
  const file = inputFile;
  const alpha = alphaInput.valueAsNumber;
  const run = ++generation;

  busy = true;
  updateButtons();
  showStatus("Preparing local analysis…", true);

  try {
    worker = new Worker(new URL("./worker.js", import.meta.url), {type: "module"});
    worker.addEventListener("message", event => {
      if (run !== generation) return;
      const message = event.data;
      if (message.type === "status") {
        showStatus(message.message, true);
      } else if (message.type === "complete") {
        complete(message.csv, file, alpha);
        stop();
        showStatus("");
      } else if (message.type === "error") {
        stop();
        showStatus("");
        showError(message.message);
      }
    });
    worker.addEventListener("error", event => {
      if (run !== generation) return;
      stop();
      showStatus("");
      showError("Could not run the analysis. " + (event.message || "Check that the WebAssembly module is available and your browser supports it."));
    });
    // A File is structured-cloned to the worker; no network transfer occurs.
    worker.postMessage({file, alpha});
  } catch (error) {
    stop();
    showStatus("");
    showError(errorMessage(error));
  }
});

window.addEventListener("pagehide", () => {
  if (worker) worker.terminate();
  if (downloadURL) URL.revokeObjectURL(downloadURL);
});

updateButtons();

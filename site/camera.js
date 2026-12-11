"use strict";

function drawStars() {
  const sky = document.querySelector(".stars");
  let seed = 712;
  const random = () => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647;
  };
  const stars = document.createDocumentFragment();
  for (let i = 0; i < 110; i += 1) {
    const star = document.createElement("i");
    const size = random() < 0.9 ? 1 : 2;
    star.style.cssText = `left:${random() * 100}%;top:${random() * 100}%;width:${size}px;height:${size}px;opacity:${0.2 + random() * 0.65}`;
    stars.append(star);
  }
  sky.append(stars);
}

async function setupCamera() {
  const reading = document.querySelector("#reading");
  const angle = document.querySelector("#angles");
  const band = document.querySelector("#band");
  const modes = document.querySelector("#modes");
  const picture = document.querySelector("#disk");
  try {
    const response = await fetch("assets/camera.json");
    if (!response.ok) throw new Error("Camera metadata unavailable");
    const data = await response.json();
    let selection = 0;
    const update = async () => {
      const request = ++selection;
      const view = angle.querySelector("input:checked").value;
      const frequency = Number(band.value);
      const quantity = modes.querySelector("input:checked").value;
      const polarized = quantity === "pol";
      const src = `assets/${quantity}-${view}-${frequency}.png`;
      const image = new Image();
      image.src = src;
      try {
        await image.decode();
        if (request !== selection) return;
        picture.src = src;
        picture.alt = `Simulated thin disk at ${view} degrees and ${data.frequencies[frequency].toExponential(3)} Hz. Color shows ${polarized ? "linear polarization fraction" : "total intensity"}.`;
        const values = polarized ? data.fractionPeaks : data.peaks;
        const peak = values[view][frequency].toLocaleString("en-US", {maximumFractionDigits: 2});
        reading.textContent = `${data.size} × ${data.size} rays · ${polarized ? `peak fraction = ${peak}%` : `peak I = ${peak}`}`;
        document.querySelector("#low").textContent = polarized ? "0%" : "Low";
        document.querySelector("#high").textContent = polarized ? `${data.fractionScale}%` : "High";
        document.querySelector("#key").classList.toggle("polarized", polarized);
      } catch {
        if (request === selection) reading.textContent = "This image could not be loaded.";
      }
    };
    modes.disabled = false;
    modes.addEventListener("change", update);
    angle.disabled = false;
    band.disabled = false;
    angle.addEventListener("change", update);
    band.addEventListener("change", update);
    await update();
  } catch {
    reading.textContent = "75° reference view · additional views unavailable";
  }
}

function setupFilters() {
  const controls = document.querySelector(".filterbuttons");
  const buttons = [...controls.querySelectorAll("button")];
  const rows = document.querySelectorAll("#benchmarks tbody tr");
  controls.hidden = false;
  for (const button of buttons) {
    button.addEventListener("click", () => {
      for (const choice of buttons) {
        choice.setAttribute("aria-pressed", String(choice === button));
      }
      for (const row of rows) {
        row.hidden = button.dataset.filter !== "all" && row.dataset.group !== button.dataset.filter;
      }
    });
  }
}

function setupBatchEstimator() {
  const form = document.querySelector("#batch-estimator");
  const result = document.querySelector("#batch-result");
  const rows = [...document.querySelectorAll("#why-rust tr[data-camera]")];
  const hours = new Intl.NumberFormat("en-US", {maximumFractionDigits: 2, minimumFractionDigits: 2});
  const dollars = new Intl.NumberFormat("en-US", {style: "currency", currency: "USD"});
  const update = () => {
    const {camera, workers, runs, rate} = form.elements;
    if (!form.checkValidity() || !Number.isSafeInteger(runs.valueAsNumber)) {
      result.textContent = "Enter a positive whole number of runs and a nonnegative hourly rate.";
      return;
    }
    const row = rows.find(r => r.dataset.camera === camera.value && r.dataset.workers === workers.value);
    const coreHoursPerSecond = runs.valueAsNumber * Number(workers.value) / 3600;
    const describe = (label, seconds) => {
      const coreHours = Number(seconds) * coreHoursPerSecond;
      const bill = coreHours * rate.valueAsNumber;
      if (!Number.isFinite(bill)) return label + " cost exceeds the supported range";
      const time = coreHours < 0.01 ? "under 0.01" : hours.format(coreHours);
      const price = bill > 0 && bill < 0.01 ? "under $0.01" : dollars.format(bill);
      return label + ": " + time + " core-hours (" + price + ")";
    };
    result.textContent = describe("Rust", row.dataset.rustSeconds) + " · " +
      describe("Fortran", row.dataset.fortranSeconds);
  };
  form.hidden = false;
  form.addEventListener("input", update);
  form.addEventListener("submit", event => event.preventDefault());
  update();
}

drawStars();
setupFilters();
setupCamera();

setupBatchEstimator();

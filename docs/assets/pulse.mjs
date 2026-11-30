import { reflectionCoefficient, samplePulse, tracerDisplacement, tube } from "./pulse-model.mjs";

const plotBounds = { left: 41, right: 307, top: 12, bottom: 101 };
const endMs = tube.endTime * 1000;
const plotX = (time) => plotBounds.left + time / tube.endTime * (plotBounds.right - plotBounds.left);
const tubeX = (position) => 22 + position / tube.length * 316;
const points = (samples, point) => Array.from({ length: samples + 1 }, (_, index) => point(index / samples));
const number = (value, digits) => value.toFixed(digits).replace(/^-0(?=\.0+$)/u, "0").replace("-", "−");

function pathFrom(coordinates) {
  return "M" + coordinates.map(([x, y]) => `${x.toFixed(2)},${y.toFixed(2)}`).join(" L");
}

function makePlot(element, { title, unit, property, factor, min, max, ticks }) {
  const y = (value) => plotBounds.bottom - (value - min) / (max - min) * (plotBounds.bottom - plotBounds.top);
  const timeTicks = [0, 30, 60, 90, endMs];
  element.insertAdjacentHTML("beforeend", `
    <div class="pulse-panel pulse-chart">
      <div class="pulse-chart-title">${title} <span data-value class="pulse-value"></span></div>
      <svg viewBox="0 0 320 142" role="img" aria-label="${title} at the fixed probe versus time">
        ${ticks.map((tick) => `
          <path class="pulse-axis ${tick === 0 ? "" : "pulse-dashed"}" d="M${plotBounds.left} ${y(tick)} H${plotBounds.right}" />
          <text x="34" y="${y(tick) + 4}" text-anchor="end">${String(tick).replace("-", "−")}</text>
        `).join("")}
        <path class="pulse-axis" d="M${plotBounds.left} ${plotBounds.top} V${plotBounds.bottom} H${plotBounds.right}" />
        ${timeTicks.map((ms) => `
          <text x="${plotX(ms / 1000)}" y="117" text-anchor="middle">${ms}</text>
        `).join("")}
        <text x="174" y="135" text-anchor="middle">Time (ms)</text>
        <path class="pulse-trace" data-trace />
        <line class="pulse-cursor" data-cursor y1="${plotBounds.top}" y2="${plotBounds.bottom}" />
        <circle class="pulse-marker" data-marker r="3.5" />
      </svg>
    </div>`);
  const chart = element.lastElementChild;
  const trace = chart.querySelector("[data-trace]");
  const cursor = chart.querySelector("[data-cursor]");
  const marker = chart.querySelector("[data-marker]");
  const readout = chart.querySelector("[data-value]");
  return {
    draw(reflection) {
      trace.setAttribute("d", pathFrom(points(endMs, (fraction) => {
        const time = fraction * tube.endTime;
        return [plotX(time), y(samplePulse(tube.probe, time, reflection)[property] * factor)];
      })));
    },
    seek(time, sample) {
      const x = plotX(time);
      const value = sample[property] * factor;
      cursor.setAttribute("x1", x);
      cursor.setAttribute("x2", x);
      marker.setAttribute("cx", x);
      marker.setAttribute("cy", y(value));
      readout.textContent = `${number(value, 2)} ${unit}`;
    },
  };
}

function wavePath(samples, component) {
  const active = samples.filter(({ pulse }) => pulse[component] !== 0);
  if (!active.length) return "";
  return pathFrom(active.map(({ x, pulse }) => [x, 69 - 18 * pulse[component] / tube.peakPressure]));
}

function mount(root) {
  const find = (name) => root.querySelector(`[data-${name}]`);
  const scrub = find("scrub");
  const load = find("load");
  const play = find("play");
  const wall = find("wall");
  const forward = find("forward");
  const backward = find("backward");
  const tracer = find("tracer");
  const timeValue = find("time");
  const displacementValue = find("displacement");
  const reflectionValue = find("reflection");
  const charts = find("charts");
  const plots = [
    makePlot(charts, { title: "Pressure change (kPa)", unit: "kPa", property: "pressure", factor: 0.001, min: -0.25, max: 0.65, ticks: [-0.2, 0, 0.6] }),
    makePlot(charts, { title: "Velocity change (cm/s)", unit: "cm/s", property: "velocity", factor: 100, min: -4, max: 10, ticks: [-3, 0, 9] }),
  ];
  const loadLabels = { "0.5": "−1/3", "1": "0", "2": "+1/3" };
  let ms = Number(scrub.value);
  let reflection = 0;
  let frame = 0;
  let previous;

  function seek(nextMs) {
    ms = nextMs;
    const time = ms / 1000;
    const samples = points(108, (fraction) => {
      const position = fraction * tube.length;
      return { x: tubeX(position), pulse: samplePulse(position, time, reflection) };
    });
    const edge = (direction) => samples.map(({ x, pulse }) => [x, 69 + direction * (23 + 10 * pulse.pressure / tube.peakPressure)]);
    wall.setAttribute("d", `${pathFrom([...edge(-1), ...edge(1).reverse()])} Z`);
    forward.setAttribute("d", wavePath(samples, "forward"));
    backward.setAttribute("d", wavePath(samples, "backward"));
    const displacement = tracerDisplacement(time, reflection);
    tracer.setAttribute("cx", tubeX(tube.tracer + displacement));
    displacementValue.textContent = `${number(displacement * 1000, 2)} mm`;
    scrub.value = Math.round(ms);
    timeValue.textContent = `${scrub.value} ms`;
    scrub.setAttribute("aria-valuetext", `${scrub.value} milliseconds`);
    const probe = samplePulse(tube.probe, time, reflection);
    plots.forEach((plot) => plot.seek(time, probe));
  }

  function selectLoad() {
    reflection = reflectionCoefficient(Number(load.value));
    reflectionValue.textContent = loadLabels[load.value];
    plots.forEach((plot) => plot.draw(reflection));
    seek(ms);
  }

  function pause() {
    cancelAnimationFrame(frame);
    frame = 0;
    previous = undefined;
    play.textContent = "Play";
  }

  function advance(timestamp) {
    if (!root.isConnected) return;
    if (previous !== undefined) seek(Math.min(endMs, ms + (timestamp - previous) / 40));
    previous = timestamp;
    if (ms === endMs) pause();
    else frame = requestAnimationFrame(advance);
  }

  load.addEventListener("change", selectLoad);
  scrub.addEventListener("input", () => {
    pause();
    seek(Number(scrub.value));
  });
  play.addEventListener("click", () => {
    if (frame) {
      pause();
      return;
    }
    if (ms === endMs) seek(0);
    play.textContent = "Pause";
    frame = requestAnimationFrame(advance);
  });
  selectLoad();
  find("fallback").hidden = true;
  find("controls").hidden = false;
  find("readouts").hidden = false;
  charts.hidden = false;
}

const mounted = new WeakSet();
function mountExperiments() {
  for (const root of document.querySelectorAll("[data-pulse-experiment]")) {
    if (mounted.has(root)) continue;
    mount(root);
    mounted.add(root);
  }
}

mountExperiments();
if (typeof document$ !== "undefined") document$.subscribe(mountExperiments);

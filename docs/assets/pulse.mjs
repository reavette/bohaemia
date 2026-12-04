import { experiment, particleDisplacement, reflectionCoefficient, samplePulse } from "./pulse-model.mjs";
import "./windkessel.mjs";

const plotBounds = { left: 41, right: 307, top: 12, bottom: 101 };
const vessel = { left: 34, width: 572, center: 130, halfHeight: 27, pressureBaseline: 60 };
const displacementScale = 14;
const plotX = (time) => plotBounds.left + time / experiment.endTime * (plotBounds.right - plotBounds.left);
const tubeX = (position) => vessel.left + position * vessel.width;
const points = (samples, point) => Array.from({ length: samples + 1 }, (_, index) => point(index / samples, index));
const number = (value, digits) => value.toFixed(digits).replace(/^-0(?=\.0+$)/u, "0").replace("-", "−");

function pathFrom(coordinates) {
  return "M" + coordinates.map(([x, y]) => `${x.toFixed(2)},${y.toFixed(2)}`).join(" L");
}

function makePlot(element, { title, property }) {
  const min = -0.4;
  const max = 1.1;
  const ticks = [-1 / 3, 0, 0.5, 1];
  const y = (value) => plotBounds.bottom - (value - min) / (max - min) * (plotBounds.bottom - plotBounds.top);
  const timeTicks = [0, 0.6, 1.2, 1.8, experiment.endTime];
  element.insertAdjacentHTML("beforeend", `
    <div class="pulse-panel pulse-chart">
      <div class="pulse-chart-title">${title} <span data-value class="pulse-value"></span></div>
      <svg viewBox="0 0 320 142" role="img" aria-label="${title} at the fixed probe versus time">
        ${ticks.map((tick) => `
          <path class="pulse-axis ${tick === 0 ? "" : "pulse-dashed"}" d="M${plotBounds.left} ${y(tick)} H${plotBounds.right}" />
          <text x="34" y="${y(tick) + 4}" text-anchor="end">${tick < 0 ? number(tick, 2) : tick}</text>
        `).join("")}
        <path class="pulse-axis" d="M${plotBounds.left} ${plotBounds.top} V${plotBounds.bottom} H${plotBounds.right}" />
        ${timeTicks.map((time) => `
          <text x="${plotX(time)}" y="117" text-anchor="middle">${time}</text>
        `).join("")}
        <text x="174" y="135" text-anchor="middle">Scaled time τ</text>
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
      trace.setAttribute("d", pathFrom(points(240, (fraction) => {
        const time = fraction * experiment.endTime;
        return [plotX(time), y(samplePulse(experiment.probe, time, reflection)[property])];
      })));
    },
    seek(time, sample) {
      const x = plotX(time);
      const value = sample[property];
      cursor.setAttribute("x1", x);
      cursor.setAttribute("x2", x);
      marker.setAttribute("cx", x);
      marker.setAttribute("cy", y(value));
      readout.textContent = number(value, 2);
    },
  };
}

function mountCharacteristics(root) {
  const find = (name) => root.querySelector(`[data-${name}]`);
  const slider = find("trace-slider");
  const load = find("trace-load");
  const loadControl = find("trace-load-control");
  const action = find("trace-action");
  const prompt = find("trace-prompt");
  const position = find("trace-position");
  const target = find("trace-target");
  const overviewTarget = find("overview-target");
  const overviewStatus = find("overview-status");
  const paths = find("trace-paths");
  const sources = find("trace-sources");
  const results = find("trace-results");
  const pressure = find("target-pressure");
  const velocity = find("target-velocity");
  const pressureBar = find("pressure-bar");
  const velocityBar = find("velocity-bar");
  const comparison = find("trace-comparison");
  const knownTime = 1.15;
  const travel = 0.05;
  const barMax = 4 / 3;
  const overviewX = (value) => 57 + value * (389 - 57);
  const x = (value) => overviewX((value - 0.60) / 0.40);
  const reflectionStatus = {
    "-1": "Lower outlet impedance produces a negative reflected pressure perturbation.",
    0: "The matched outlet produces zero reflection. The dashed line denotes the upstream characteristic.",
    1: "Higher outlet impedance produces a positive reflected pressure perturbation.",
  };
  const families = [
    { name: "plus", direction: -1, invariant: (sample) => sample.forward },
    { name: "minus", direction: 1, invariant: (sample) => -sample.backward },
  ].map(({ name, ...family }) => ({
    ...family,
    path: find(`trace-${name}`),
    foot: find(`foot-${name}`),
    label: find(`label-${name}`),
    source: find(`source-${name}`),
    value: find(`value-${name}`),
  }));
  const steps = [
    { action: "Characteristic paths", prompt: "Local state reconstruction from data at τ = 1.15." },
    { action: "Reconstructed state", prompt: "Each characteristic supplies the invariant evaluated at its foot." },
    { action: "Reset", prompt: "The invariant difference and sum determine the reconstructed state." },
  ];
  let step = 0;

  function draw() {
    const targetPosition = Number(slider.value);
    const targetX = x(targetPosition);
    const reflection = reflectionCoefficient(Number(load.value));
    target.setAttribute("transform", `translate(${targetX} 29)`);
    overviewTarget.setAttribute("cx", overviewX(targetPosition));
    root.toggleAttribute("data-matched-outlet", reflection === 0);
    overviewStatus.textContent = reflectionStatus[Math.sign(reflection)];
    position.textContent = number(targetPosition, 2);
    slider.setAttribute("aria-valuetext", `Scaled position ${position.textContent}`);

    const [plus, minus] = families.map((family) => {
      const sourcePosition = targetPosition + family.direction * travel;
      const footX = x(sourcePosition);
      const middleX = (targetX + footX) / 2;
      const value = family.invariant(samplePulse(sourcePosition, knownTime, reflection));
      family.path.setAttribute("d", `M${targetX} 29 L${middleX} 70.5 L${footX} 112`);
      family.foot.setAttribute("cx", footX);
      family.label.setAttribute("x", middleX + family.direction * 10);
      family.source.textContent = number(sourcePosition, 2);
      family.value.textContent = number(value, 2);
      return value;
    });

    const scaledPressure = plus - minus;
    const scaledVelocity = plus + minus;
    pressure.textContent = number(scaledPressure, 2);
    velocity.textContent = number(scaledVelocity, 2);
    pressureBar.style.transform = `scaleX(${scaledPressure / barMax})`;
    velocityBar.style.transform = `scaleX(${scaledVelocity / barMax})`;
    if (Math.abs(plus) + Math.abs(minus) < Number.EPSILON) {
      comparison.textContent = "Both paths carry zero perturbation at this target.";
    } else if (reflection === 0) {
      comparison.textContent = "The matched outlet returns zero. Both scaled results equal the incoming value.";
    } else {
      comparison.textContent = reflection > 0
        ? "The reflected contribution raises pressure and lowers fluid velocity relative to the matched outlet."
        : "The reflected contribution lowers pressure and raises fluid velocity relative to the matched outlet.";
    }
  }

  function showStep() {
    action.textContent = steps[step].action;
    prompt.textContent = steps[step].prompt;
    paths.toggleAttribute("hidden", step === 0);
    sources.hidden = step === 0;
    results.hidden = step < 2;
    loadControl.hidden = step < 2;
  }

  action.addEventListener("click", () => {
    step = (step + 1) % steps.length;
    if (step === 0) {
      slider.value = slider.defaultValue;
      load.selectedIndex = Array.from(load.options).findIndex((option) => option.defaultSelected);
      draw();
    }
    showStep();
  });
  slider.addEventListener("input", draw);
  load.addEventListener("change", draw);
  draw();
  showStep();
  find("trace-fallback").hidden = true;
  find("trace-interactive").hidden = false;
}

function wavePath(samples, component) {
  const active = samples.filter(({ pulse }) => pulse[component] !== 0);
  if (!active.length) return "";
  return pathFrom(active.map(({ x, pulse }) => [x, vessel.pressureBaseline - 29 * pulse[component]]));
}

function makeParticles(group) {
  const particles = points(23, (fraction, index) => {
    const position = 0.025 + 0.95 * fraction;
    const dot = document.createElementNS("http://www.w3.org/2000/svg", "circle");
    const lane = index % 2 === 0 ? -14 : 14;
    dot.setAttribute("cy", vessel.center + lane + (index % 3 - 1) * 4);
    dot.setAttribute("r", 1.7 + (index % 4) * 0.3);
    return { position, dot };
  });
  group.replaceChildren(...particles.map(({ dot }) => dot));
  return particles;
}

function flowArrow(position, time, reflection) {
  const { velocity } = samplePulse(position, time, reflection);
  const length = 36 * velocity;
  if (Math.abs(length) < 4) return "";

  const origin = tubeX(position);
  const tip = origin + length / 2;
  const tail = origin - length / 2;
  const head = tip - Math.sign(length) * Math.min(6, Math.abs(length) / 2);
  const y = vessel.center;
  return `M${tail},${y} H${tip} M${head},${y - 4} L${tip},${y} L${head},${y + 4}`;
}

function mount(root) {
  const find = (name) => root.querySelector(`[data-${name}]`);
  const scrub = find("scrub");
  const load = find("load");
  const play = find("play");
  const wall = find("wall");
  const forward = find("forward");
  const backward = find("backward");
  const particles = makeParticles(find("particles"));
  const flow = find("flow");
  const tracer = find("tracer");
  const timeValue = find("time");
  const displacementValue = find("displacement");
  const reflectionValue = find("reflection");
  const charts = find("charts");
  const plots = charts ? [
    makePlot(charts, { title: "Scaled pressure change", property: "pressure" }),
    makePlot(charts, { title: "Scaled fluid velocity", property: "velocity" }),
  ] : [];
  const loadLabels = { "0.5": "−1/3", "1": "0", "2": "+1/3" };
  let time = Number(scrub.value);
  let reflection = 0;
  let frame = 0;
  let previous;

  function seek(nextTime) {
    time = nextTime;
    const samples = points(108, (position) => ({
      x: tubeX(position),
      pulse: samplePulse(position, time, reflection),
    }));
    const edge = (direction) => samples.map(({ x, pulse }) => {
      const radius = vessel.halfHeight + 8 * pulse.pressure;
      return [x, vessel.center + direction * radius];
    });
    wall.setAttribute("d", `${pathFrom([...edge(-1), ...edge(1).reverse()])} Z`);
    forward.setAttribute("d", wavePath(samples, "forward"));
    backward.setAttribute("d", wavePath(samples, "backward"));
    flow.setAttribute("d", points(9, (fraction) => flowArrow(0.06 + 0.88 * fraction, time, reflection)).join(" "));
    for (const { position, dot } of particles) {
      const displacement = particleDisplacement(position, time, reflection);
      dot.setAttribute("cx", tubeX(position + displacementScale * displacement));
    }
    const displacement = particleDisplacement(experiment.tracer, time, reflection);
    tracer.setAttribute("cx", tubeX(experiment.tracer + displacementScale * displacement));
    displacementValue.textContent = `${number(displacement * 100, 2)}%`;
    const displayTime = time.toFixed(2);
    scrub.value = displayTime;
    timeValue.textContent = displayTime;
    scrub.setAttribute("aria-valuetext", `${displayTime} outlet travel times`);
    const probe = samplePulse(experiment.probe, time, reflection);
    plots.forEach((plot) => plot.seek(time, probe));
  }

  function selectLoad() {
    reflection = reflectionCoefficient(Number(load.value));
    reflectionValue.textContent = loadLabels[load.value];
    plots.forEach((plot) => plot.draw(reflection));
    seek(time);
  }

  function pause() {
    cancelAnimationFrame(frame);
    frame = 0;
    previous = undefined;
    play.textContent = "Play";
  }

  function advance(timestamp) {
    if (!root.isConnected) return;
    if (previous !== undefined) seek(Math.min(experiment.endTime, time + (timestamp - previous) / 2000));
    previous = timestamp;
    if (time === experiment.endTime) pause();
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
    if (time === experiment.endTime) seek(0);
    play.textContent = "Pause";
    frame = requestAnimationFrame(advance);
  });
  selectLoad();
  find("fallback").hidden = true;
  find("controls").hidden = false;
  find("readouts").hidden = false;
  if (charts) charts.hidden = false;
}

const mounted = new WeakSet();
function mountExperiments() {
  for (const root of document.querySelectorAll("[data-pulse-experiment], [data-characteristic-experiment]")) {
    if (mounted.has(root)) continue;
    if (root.hasAttribute("data-characteristic-experiment")) mountCharacteristics(root);
    else mount(root);
    mounted.add(root);
  }
}

mountExperiments();
if (typeof document$ !== "undefined") document$.subscribe(mountExperiments);

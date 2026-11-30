import { experiment, particleDisplacement, reflectionCoefficient, samplePulse } from "./pulse-model.mjs";

const plotBounds = { left: 41, right: 307, top: 12, bottom: 101 };
const characteristicBounds = { left: 44, right: 310, top: 22, bottom: 214 };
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

function makeCharacteristics(panel, inspectOutlet) {
  const find = (name) => panel.querySelector(`[data-${name}]`);
  const cursor = find("characteristic-cursor");
  const incident = find("incident-slice");
  const reflected = find("reflected-slice");
  const returnDescription = find("return-description");
  const outletStage = find("outlet-stage");
  const outletPlus = find("outlet-plus");
  const outletMinus = find("outlet-minus");
  const outletArea = find("outlet-area");
  const outletVelocity = find("outlet-velocity");
  const button = find("inspect-outlet");
  const { left, right, top, bottom } = characteristicBounds;
  const positionX = (position) => left + position * (right - left);

  function drawSlice(path, start, end, y) {
    const first = Math.max(0, start);
    const last = Math.min(1, end);
    path.setAttribute("d", first < last ? `M${positionX(first)} ${y} H${positionX(last)}` : "");
  }

  button.addEventListener("click", inspectOutlet);
  button.hidden = false;
  return {
    draw(reflection) {
      panel.toggleAttribute("data-has-reflection", reflection !== 0);
      returnDescription.textContent = reflection === 0
        ? "The dashed line shows the return path. A matched load produces no reflected pulse."
        : "The dashed line shows the reflected front. Its tail returns to the inlet at τ = 2.40.";
    },
    seek(time, reflection) {
      const y = bottom - time / experiment.endTime * (bottom - top);
      cursor.setAttribute("d", `M${left} ${y} H${right}`);
      drawSlice(incident, time - experiment.pulseDuration, time, y);
      if (reflection === 0) reflected.setAttribute("d", "");
      else drawSlice(reflected, 2 - time, 2 + experiment.pulseDuration - time, y);

      const atOutlet = time >= 1 && time <= 1 + experiment.pulseDuration;
      panel.toggleAttribute("data-at-outlet", atOutlet);
      outletStage.textContent = atOutlet ? "The incident pulse is at the outlet."
        : time < 1 ? "The incident pulse has yet to reach the outlet."
          : "The incident pulse has passed the outlet.";
      const outlet = samplePulse(1, time, reflection);
      outletPlus.textContent = number(outlet.forward, 2);
      outletMinus.textContent = number(-outlet.backward, 2);
      outletArea.textContent = number(outlet.pressure, 2);
      outletVelocity.textContent = number(outlet.velocity, 2);
    },
  };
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
  const characteristicsPanel = find("characteristics");
  const characteristics = characteristicsPanel && makeCharacteristics(characteristicsPanel, () => {
    pause();
    seek(1 + experiment.pulseDuration / 2);
  });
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
    characteristics?.seek(time, reflection);
  }

  function selectLoad() {
    reflection = reflectionCoefficient(Number(load.value));
    reflectionValue.textContent = loadLabels[load.value];
    plots.forEach((plot) => plot.draw(reflection));
    characteristics?.draw(reflection);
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
  if (root.dataset.initialLoad) load.value = root.dataset.initialLoad;
  selectLoad();
  find("fallback").hidden = true;
  find("controls").hidden = false;
  find("readouts").hidden = false;
  if (charts) charts.hidden = false;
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

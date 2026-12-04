const endTime = 1.20;
const fitStart = 0.05;
const fitEnd = 0.30;
const fitSamples = 51;

function pulse(time, start, duration, amplitude) {
  const fraction = (time - start) / duration;
  if (fraction <= 0 || fraction >= 1) return { pressure: 0, rate: 0 };

  const angle = Math.PI * fraction;
  return {
    pressure: amplitude * Math.sin(angle) ** 2,
    rate: amplitude * Math.PI / duration * Math.sin(2 * angle),
  };
}

export function sampleProbe(time, reflectionArrival) {
  const forward = pulse(time, 0, 0.8, 1);
  const backward = pulse(time, reflectionArrival, 0.48, 0.23);
  const forwardIntensity = forward.rate ** 2;
  const backwardIntensity = -(backward.rate ** 2);
  return {
    pressure: forward.pressure + backward.pressure,
    velocity: forward.pressure - backward.pressure,
    forward: forwardIntensity,
    backward: backwardIntensity,
    net: forwardIntensity + backwardIntensity,
  };
}

export function fitProbeSpeeds(reflectionArrival) {
  const samples = Array.from({ length: fitSamples }, (_, i) =>
    sampleProbe(fitStart + (fitEnd - fitStart) * i / (fitSamples - 1), reflectionArrival));
  const mean = (property) => samples.reduce((sum, sample) => sum + sample[property], 0) / samples.length;
  const meanPressure = mean("pressure");
  const meanVelocity = mean("velocity");
  let covariance = 0;
  let pressureVariance = 0;
  let velocityVariance = 0;
  for (const { pressure, velocity } of samples) {
    const dp = pressure - meanPressure;
    const du = velocity - meanVelocity;
    covariance += dp * du;
    pressureVariance += dp * dp;
    velocityVariance += du * du;
  }
  // In this elastic example, scaled log-diameter equals scaled pressure.
  return { pu: covariance / velocityVariance, du: covariance / pressureVariance };
}

const plotX = (time) => 61 + 352 * time / endTime;
const traceY = (value) => 133 - 80 * value;
const intensityY = (value) => 280.2 - 5.95 * value;
const projections = {
  pressure: traceY, velocity: traceY,
  forward: intensityY, backward: intensityY, net: intensityY,
};

export function probePaths(reflectionArrival, segments = 180) {
  const samples = Array.from({ length: segments + 1 }, (_, index) => {
    const time = index * endTime / segments;
    return { x: plotX(time).toFixed(2), ...sampleProbe(time, reflectionArrival) };
  });
  return Object.fromEntries(Object.entries(projections).map(([name, project]) => [
    name, `M${samples.map((sample) => `${sample.x} ${project(sample[name]).toFixed(2)}`).join(" L")}`,
  ]));
}

function mountWaveIntensity(root) {
  const find = (name) => root.querySelector(`[data-wi-${name}]`);
  const slider = find("arrival");
  const arrivalValue = find("arrival-value");
  const line = find("arrival-line");
  const status = find("status");
  const pu = find("pu");
  const du = find("du");
  const paths = Object.keys(projections).map((name) => [name, find(`${name}-line`)]);

  function draw() {
    const arrival = Number(slider.value);
    const position = plotX(arrival).toFixed(2);
    const traces = probePaths(arrival);
    const fits = fitProbeSpeeds(arrival);
    for (const [name, path] of paths) path.setAttribute("d", traces[name]);
    line.setAttribute("d", `M${position} 33 V304`);
    arrivalValue.textContent = arrival.toFixed(2);
    slider.setAttribute("aria-valuetext", `Scaled time ${arrivalValue.textContent}`);
    pu.textContent = fits.pu.toFixed(3);
    du.textContent = fits.du.toFixed(3);
    status.textContent = arrival < fitEnd
      ? "The returning wave overlaps the fitting interval."
      : "The fit uses the forward wave only.";
  }

  slider.addEventListener("input", draw);
  draw();
  find("controls").hidden = false;
}

const mounted = new WeakSet();
function mountWaveIntensityExperiments() {
  for (const root of document.querySelectorAll("[data-wi-experiment]")) {
    if (mounted.has(root)) continue;
    mountWaveIntensity(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountWaveIntensityExperiments();
  if (typeof document$ !== "undefined") document$.subscribe(mountWaveIntensityExperiments);
}

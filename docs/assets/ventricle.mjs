export const cardiacCycle = Object.freeze({
  duration: 0.80,
  aorticOpening: 0.11,
  aorticClosure: 0.40,
  mitralOpening: 0.56,
  endDiastolicVolume: 120e-6,
  strokeVolume: 60e-6,
  peakActivation: 0.27,
  relaxationStart: 0.32,
  relaxationEnd: 0.58,
  deadVolume: -2e-6,
  elastance: 1.6 * 133.322 * 1e6,
  passivePressure: 2.3 * 133.322,
  passiveStiffness: 0.011 * 1e6,
  aorticArea: 6e-4,
  density: 1060,
  waveSpeed: 6,
});

const mmHg = 133.322;
const toVolumeDisplay = (volume) => volume * 1e6;
const toPressureDisplay = (pressure) => pressure / mmHg;

export function activationAt(time) {
  const { peakActivation, relaxationStart, relaxationEnd } = cardiacCycle;
  if (time < peakActivation) return (1 - Math.cos(Math.PI * time / peakActivation)) / 2;
  if (time <= relaxationStart) return 1;
  if (time >= relaxationEnd) return 0;
  return (1 + Math.cos(Math.PI * (time - relaxationStart) / (relaxationEnd - relaxationStart))) / 2;
}

export function ventricularPressure(volume, activation) {
  const { elastance, deadVolume, passivePressure, passiveStiffness } = cardiacCycle;
  const systolic = elastance * (volume - deadVolume);
  const diastolic = passivePressure * Math.exp(passiveStiffness * volume);
  return activation * systolic + (1 - activation) * diastolic;
}

function flowPulse(time, start, end) {
  const { strokeVolume } = cardiacCycle;
  if (time <= start) return { flow: 0, rate: 0, integral: 0 };
  if (time >= end) return { flow: 0, rate: 0, integral: strokeVolume };
  const duration = end - start;
  const phase = (time - start) / duration;
  const phaseAngle = 2 * Math.PI * phase;
  return {
    flow: strokeVolume * (1 - Math.cos(phaseAngle)) / duration,
    rate: strokeVolume * 2 * Math.PI * Math.sin(phaseAngle) / (duration ** 2),
    integral: strokeVolume * (phase - Math.sin(phaseAngle) / (2 * Math.PI)),
  };
}

export function sampleCycle(time) {
  const { aorticOpening, aorticClosure, mitralOpening, duration, endDiastolicVolume, aorticArea,
    density, waveSpeed } = cardiacCycle;
  const ejection = flowPulse(time, aorticOpening, aorticClosure);
  const filling = flowPulse(time, mitralOpening, duration);
  const volume = endDiastolicVolume + filling.integral - ejection.integral;
  return {
    volume,
    pressure: ventricularPressure(volume, activationAt(time)),
    aorticFlow: ejection.flow,
    mitralFlow: filling.flow,
    forwardIntensity: density * waveSpeed * (ejection.rate / aorticArea) ** 2,
  };
}

const timeX = (time) => 53 + 290 * time / cardiacCycle.duration;
const volumeX = (volume) => 63 + 275 * (toVolumeDisplay(volume) - 40) / 90;
const pressureY = (pressure) => 188 - 151 * toPressureDisplay(pressure) / 160;
const flowY = (flow) => 100 - 62 * toVolumeDisplay(flow) / 450;
const intensityY = (intensity) => 194 - 58 * intensity / 400000;
const point = (x, y) => `${x.toFixed(2)} ${y.toFixed(2)}`;

export function cyclePaths(segments = 160) {
  const samples = Array.from({ length: segments + 1 }, (_, index) => {
    const time = index * cardiacCycle.duration / segments;
    return { time, ...sampleCycle(time) };
  });
  return {
    pv: "M" + samples.map(({ volume, pressure }) => point(volumeX(volume), pressureY(pressure))).join(" L") + " Z",
    flow: "M" + samples.map(({ time, aorticFlow }) => point(timeX(time), flowY(aorticFlow))).join(" L"),
    intensity: "M" + samples.map(({ time, forwardIntensity }) => point(timeX(time), intensityY(forwardIntensity))).join(" L"),
  };
}

function mountVentricle(root) {
  const find = (name) => root.querySelector(`[data-ventricle-${name}]`);
  const time = find("time");
  const timeValue = find("time-value");
  const cursor = find("cursor");
  const pvMarker = find("pv-marker");
  const flowMarker = find("flow-marker");
  const intensityMarker = find("intensity-marker");
  const volumeValue = find("volume-value");
  const pressureValue = find("pressure-value");
  const flowValue = find("flow-value");
  const intensityValue = find("intensity-value");
  const phaseName = find("phase");
  const { aorticOpening, aorticClosure, mitralOpening } = cardiacCycle;
  for (const [name, path] of Object.entries(cyclePaths())) {
    find(`${name}-path`).setAttribute("d", path);
  }

  function moveMarker(marker, x, y) {
    marker.setAttribute("cx", x);
    marker.setAttribute("cy", y);
  }

  function seek() {
    const t = Number(time.value);
    const sample = sampleCycle(t);
    const x = timeX(t);
    cursor.setAttribute("d", `M${x} 38 V194`);
    moveMarker(pvMarker, volumeX(sample.volume), pressureY(sample.pressure));
    moveMarker(flowMarker, x, flowY(sample.aorticFlow));
    moveMarker(intensityMarker, x, intensityY(sample.forwardIntensity));
    timeValue.textContent = t.toFixed(2);
    time.setAttribute("aria-valuetext", `${timeValue.textContent} seconds`);
    volumeValue.textContent = toVolumeDisplay(sample.volume).toFixed(1);
    pressureValue.textContent = toPressureDisplay(sample.pressure).toFixed(1);
    flowValue.textContent = toVolumeDisplay(sample.aorticFlow).toFixed(1);
    intensityValue.textContent = (sample.forwardIntensity / 1e6).toFixed(3);
    phaseName.textContent = t === aorticOpening ? "Aortic opening"
      : t === aorticClosure ? "Aortic closure"
        : t < aorticOpening ? "Isovolumic contraction"
          : t < aorticClosure ? "Ejection"
            : t < mitralOpening ? "Isovolumic relaxation" : "Ventricular filling";
  }

  function jump(eventTime) {
    time.value = String(eventTime);
    seek();
  }

  time.addEventListener("input", seek);
  find("opening").addEventListener("click", () => jump(aorticOpening));
  find("closure").addEventListener("click", () => jump(aorticClosure));
  seek();
  find("controls").hidden = false;
}

const mounted = new WeakSet();
function mountVentricles() {
  for (const root of document.querySelectorAll("[data-ventricle-experiment]")) {
    if (mounted.has(root)) continue;
    mountVentricle(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountVentricles();
  if (typeof document$ !== "undefined") document$.subscribe(mountVentricles);
}

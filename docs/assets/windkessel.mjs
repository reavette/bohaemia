export function windkesselSample(time, resistanceRatio, decayTime) {
  const flow = time < 1 ? 1 : 0;
  const fillingTime = Math.min(time, 1);
  const drainageTime = Math.max(0, time - 1);
  const storage = -Math.expm1(-fillingTime / decayTime) * Math.exp(-drainageTime / decayTime);
  return { flow, storage, outlet: storage + resistanceRatio * flow };
}

const plotX = (time) => 55 + 84.5 * time;
const plotY = (pressure) => 224 - 72 * pressure;
const point = (time, pressure) => `${plotX(time).toFixed(2)} ${plotY(pressure).toFixed(2)}`;
const path = (points) => `M${points.join(" L")}`;
const times = Array.from({ length: 97 }, (_, index) => index / 24);

function mountWindkessel(root) {
  const find = (name) => root.querySelector(`[data-rcr-${name}]`);
  const time = find("time");
  const resistance = find("resistance");
  const decay = find("decay");
  const outletTrace = find("outlet-trace");
  const storageTrace = find("storage-trace");
  const cursor = find("cursor");
  const outletMarker = find("outlet-marker");
  const storageMarker = find("storage-marker");
  const timeValue = find("time-value");
  const resistanceValue = find("resistance-value");
  const decayValue = find("decay-value");
  const outletValue = find("outlet-value");
  const storageValue = find("storage-value");
  const jumpValue = find("jump-value");

  function seek() {
    const current = Number(time.value);
    const { storage, outlet } = windkesselSample(current, Number(resistance.value), Number(decay.value));
    const x = plotX(current);
    cursor.setAttribute("d", `M${x} 49 V224`);
    outletMarker.setAttribute("cx", x);
    outletMarker.setAttribute("cy", plotY(outlet));
    storageMarker.setAttribute("cx", x);
    storageMarker.setAttribute("cy", plotY(storage));
    timeValue.textContent = current.toFixed(2);
    time.setAttribute("aria-valuetext", `${timeValue.textContent} pulse durations`);
    outletValue.textContent = outlet.toFixed(2);
    storageValue.textContent = storage.toFixed(2);
  }

  function draw() {
    const ratio = Number(resistance.value);
    const scale = Number(decay.value);
    const samples = times.map((current) => windkesselSample(current, ratio, scale));
    storageTrace.setAttribute("d", path(times.map((current, index) => point(current, samples[index].storage))));
    // Add the left limit before the right-continuous sample at flow cessation.
    const outletPoints = times.flatMap((current, index) => current === 1
      ? [point(current, samples[index].storage + ratio), point(current, samples[index].outlet)]
      : [point(current, samples[index].outlet)]);
    outletTrace.setAttribute("d", path(outletPoints));
    resistanceValue.textContent = ratio.toFixed(2);
    decayValue.textContent = scale.toFixed(2);
    jumpValue.textContent = resistanceValue.textContent;
    decay.setAttribute("aria-valuetext", `${decayValue.textContent} pulse durations`);
    seek();
  }

  time.addEventListener("input", seek);
  resistance.addEventListener("input", draw);
  decay.addEventListener("input", draw);
  draw();
  find("controls").hidden = false;
}

const mounted = new WeakSet();
function mountWindkessels() {
  for (const root of document.querySelectorAll("[data-windkessel-experiment]")) {
    if (mounted.has(root)) continue;
    mountWindkessel(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountWindkessels();
  if (typeof document$ !== "undefined") document$.subscribe(mountWindkessels);
}

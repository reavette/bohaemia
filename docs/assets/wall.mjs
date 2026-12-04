export const diameterAmplitude = 0.18;

export function scaledElasticPressure(diameterRatio, alpha) {
  const logAreaRatio = 2 * Math.log(diameterRatio);
  return alpha === 0 ? logAreaRatio : -Math.log1p(-alpha * logAreaRatio) / alpha;
}

export function wallCycleSample(phase, alpha, viscosity) {
  const angle = 2 * Math.PI * phase;
  const diameter = 1 + diameterAmplitude * (1 - Math.cos(angle)) / 2;
  const pressure = scaledElasticPressure(diameter, alpha)
    + viscosity * Math.PI * diameterAmplitude * Math.sin(angle);
  return { diameter, pressure };
}

const plotX = (diameter) => 62 + 352 * (diameter - 1) / diameterAmplitude;
const plotY = (pressure) => 218 - 194 * (pressure + 0.1) / 0.9;
const point = (diameter, pressure) => `${plotX(diameter).toFixed(2)} ${plotY(pressure).toFixed(2)}`;
const phases = Array.from({ length: 161 }, (_, index) => index / 160);

function mountWall(root) {
  const find = (name) => root.querySelector(`[data-wall-${name}]`);
  const alpha = find("alpha");
  const viscosity = find("viscosity");
  const alphaValue = find("alpha-value");
  const viscosityValue = find("viscosity-value");
  const elastic = find("elastic");
  const cycle = find("cycle");
  const fill = find("fill");
  const gapLine = find("gap-line");
  const peakValue = find("peak");
  const gapValue = find("gap");

  function draw() {
    const stiffening = Number(alpha.value);
    const damping = Number(viscosity.value);
    alphaValue.textContent = stiffening.toFixed(1);
    viscosityValue.textContent = damping.toFixed(2);
    const elasticPoints = phases.map((phase) => {
      const diameter = 1 + diameterAmplitude * phase;
      return point(diameter, scaledElasticPressure(diameter, stiffening));
    });
    elastic.setAttribute("d", `M${elasticPoints.join(" L")}`);
    for (const element of [cycle, fill, gapLine]) {
      element.toggleAttribute("hidden", damping === 0);
    }
    const cyclePoints = phases.map((phase) => {
      const { diameter, pressure } = wallCycleSample(phase, stiffening, damping);
      return point(diameter, pressure);
    });
    const cyclePath = `M${cyclePoints.join(" L")}`;
    cycle.setAttribute("d", cyclePath);
    fill.setAttribute("d", `${cyclePath} Z`);
    const expansion = wallCycleSample(0.25, stiffening, damping);
    const contraction = wallCycleSample(0.75, stiffening, damping);
    gapLine.setAttribute("d", `M${point(expansion.diameter, expansion.pressure)} L${point(contraction.diameter, contraction.pressure)}`);
    peakValue.textContent = scaledElasticPressure(1 + diameterAmplitude, stiffening).toFixed(2);
    gapValue.textContent = (expansion.pressure - contraction.pressure).toFixed(2);
  }

  alpha.addEventListener("input", draw);
  viscosity.addEventListener("input", draw);
  draw();
  find("controls").hidden = false;
}

const mounted = new WeakSet();
function mountWalls() {
  for (const root of document.querySelectorAll("[data-wall-experiment]")) {
    if (mounted.has(root)) continue;
    mountWall(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountWalls();
  if (typeof document$ !== "undefined") document$.subscribe(mountWalls);
}

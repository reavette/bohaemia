export function inletResponse(prescribedFlow, returningPressure) {
  const forwardPressure = prescribedFlow + returningPressure;
  return {
    "forward-pressure": forwardPressure,
    "return-pressure": returningPressure,
    "net-pressure": forwardPressure + returningPressure,
    "forward-flow": forwardPressure,
    "return-flow": -returningPressure,
    "net-flow": prescribedFlow,
  };
}

const zeroX = 249;
const units = 64.5;
const signed = (value) => value > 0 ? `+${value.toFixed(2)}` : value.toFixed(2).replace("-", "−");

function mountInlet(root) {
  const find = (name) => root.querySelector(`[data-inlet-${name}]`);
  const flow = find("flow");
  const returning = find("return");
  const flowValue = find("flow-value");
  const returnValue = find("return-value");
  const pressure = find("pressure");
  const netFlow = find("net-flow");
  const bars = root.querySelectorAll("[data-inlet-bar]");

  function draw() {
    const prescribed = Number(flow.value);
    const returningPressure = Number(returning.value);
    const result = inletResponse(prescribed, returningPressure);
    for (const bar of bars) {
      const extent = units * result[bar.dataset.inletBar];
      bar.setAttribute("x", zeroX + Math.min(extent, 0));
      bar.setAttribute("width", Math.abs(extent));
    }
    flowValue.textContent = prescribed.toFixed(2);
    returnValue.textContent = signed(returningPressure);
    pressure.textContent = signed(result["net-pressure"]);
    netFlow.textContent = flowValue.textContent;
    flow.setAttribute("aria-valuetext", flowValue.textContent);
    returning.setAttribute("aria-valuetext", returnValue.textContent);
  }

  flow.addEventListener("input", draw);
  returning.addEventListener("input", draw);
  draw();
  find("controls").hidden = false;
}

const mounted = new WeakSet();
function mountInlets() {
  for (const root of document.querySelectorAll("[data-inlet-experiment]")) {
    if (mounted.has(root)) continue;
    mountInlet(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountInlets();
  if (typeof document$ !== "undefined") document$.subscribe(mountInlets);
}

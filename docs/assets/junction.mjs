export function junctionResponse(total, share) {
  const reflection = (1 - total) / (1 + total);
  const pressure = 1 + reflection;
  const parentFlow = total * pressure;
  return {
    reflection,
    pressure,
    parentFlow,
    firstFlow: share * parentFlow,
    secondFlow: (1 - share) * parentFlow,
  };
}

function mountJunction(root) {
  const find = (name) => root.querySelector(`[data-${name}]`);
  const total = find("junction-total");
  const share = find("junction-share");
  const totalValue = find("total-value");
  const shareValue = find("share-value");
  const reflected = find("junction-reflected");
  const summary = find("junction-summary");
  const reflectionValue = find("junction-reflection");
  const pressureValue = find("junction-pressure");
  const branches = ["parent", "first", "second"].map((name) => ({
    path: find(`junction-${name}-path`),
    value: find(`junction-${name}`),
    flow: `${name}Flow`,
  }));

  function draw() {
    const totalRatio = Number(total.value);
    const percentage = Number(share.value);
    const response = junctionResponse(totalRatio, percentage / 100);
    const { reflection, pressure } = response;
    const pressureResult = reflection === 0 ? "Zero pressure reflection."
      : reflection > 0 ? "Positive pressure reflection." : "Negative pressure reflection.";

    totalValue.textContent = totalRatio.toFixed(2);
    shareValue.textContent = `${percentage}%`;
    total.setAttribute("aria-valuetext", `${totalValue.textContent} times the parent admittance${reflection === 0 ? ", matched" : ""}`);
    share.setAttribute("aria-valuetext", shareValue.textContent);
    reflected.toggleAttribute("hidden", reflection === 0);
    reflectionValue.textContent = reflection.toFixed(2).replace("-", "−");
    pressureValue.textContent = pressure.toFixed(2);
    for (const { path, value, flow } of branches) {
      path.setAttribute("stroke-width", 8 * response[flow]);
      value.textContent = response[flow].toFixed(2);
    }
    summary.textContent = `${pressureResult} Daughter 1 carries ${percentage}% of the transmitted flow.`;
  }

  total.addEventListener("input", draw);
  share.addEventListener("input", draw);
  draw();
  find("junction-controls").hidden = false;
}

const mounted = new WeakSet();
function mountJunctions() {
  for (const root of document.querySelectorAll("[data-junction-experiment]")) {
    if (mounted.has(root)) continue;
    mountJunction(root);
    mounted.add(root);
  }
}

if (typeof document !== "undefined") {
  mountJunctions();
  if (typeof document$ !== "undefined") document$.subscribe(mountJunctions);
}

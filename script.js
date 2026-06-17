// =============================
// CONFIGURATION & UI
// =============================
const METHODS_CONFIG = {
  bisection: { headers: ["Iter", "xl", "f(xl)", "xu", "f(xu)", "xr", "f(xr)", "Error %"], inputs: ["xl", "xu"], rootIndex: 5 },
  falsePosition: { headers: ["Iter", "xl", "f(xl)", "xu", "f(xu)", "xr", "f(xr)", "Error %"], inputs: ["xl", "xu"], rootIndex: 5 },
  newton: { headers: ["Iter", "xi", "f(xi)", "f'(xi)", "xi+1", "Error %"], inputs: ["x0"], rootIndex: 4 },
  secant: { headers: ["Iter", "xi-1", "f(xi-1)", "xi", "f(xi)","xi+1" ,"Error %"], inputs: ["x-1", "x0"], rootIndex: 5 },
  fixedPoint: { headers: ["Iter", "xi", "xi+1", "g(xi+1)", "Error %"], inputs: ["x0"], rootIndex: 2 }
};
document.addEventListener("DOMContentLoaded", updateParameters);

function updateParameters() {
  const method = document.getElementById("method").value;
  const container = document.getElementById("parameters-container");
  const inputs = METHODS_CONFIG[method].inputs;
  container.innerHTML = inputs.map(id => 
    `<div class="input-group">
      <label>${id}:</label>
      <input type="number" id="${id}" value="${id.includes('u') || id.includes('1') ? 2 : 1}">
    </div>`
  ).join('');
  if (method === "fixedPoint") {
  container.innerHTML += `<input type="text" id="gEquation" placeholder="g(x)">`;
}
}

// =============================
// MATH CORE
// =============================
const parseEquation = (eq) => {
  const formatted = eq
    .replace(/\^/g, "**")
    .replace(/(sin|cos|tan|sqrt|exp|log)/g, "Math.$1")
    .replace(/(\d)(x)/g, "$1*$2")
    .replace(/(\$)(\d|x)/g, "$1*$2");
  return new Function("x", `return ${formatted}`);
};

const f = (func, x) => {
  try { return func(x); }
  catch { return NaN; }
};

const df = (func, x, h = 1e-6) => (f(func, x + h) - f(func, x - h)) / (2 * h);

// =============================
// METHODS (SAFE + STABLE)
// =============================
function bisection(func, xl, xu, es, maxIter, criteria) {
  let data = [], iter = 1, xr, prev, error = 100;
  if (f(func, xl) * f(func, xu) >= 0) throw new Error("Invalid interval");
  
  while ((criteria === "error" ? error > es : iter <= maxIter)) {
    xr = (xl + xu) / 2;

    if (iter > 1) error = Math.abs((xr - prev) / xr) * 100;
    data.push([
  iter,
  xl, f(func, xl),
  xu, f(func, xu),
  xr, f(func, xr),
  iter === 1 ? "-" : error
             ]);
    
    if (f(func, xl) * f(func, xr) < 0) xu = xr;
    else xl = xr;
    prev = xr;
     iter++;
  }
  return data;
}

function falsePosition(func, xl, xu, es, maxIter, criteria) {
  let data = [], iter = 1, xr, prev, error = 100;
  if (f(func, xl) * f(func, xu) >= 0) throw new Error("Invalid interval");
  
  while ((criteria === "error" ? error > es : iter <= maxIter)) {
    xr = (xu * f(func, xl) - xl * f(func, xu)) / (f(func, xl) - f(func, xu));
    if (iter > 1) error = Math.abs((xr - prev) / xr) * 100;

    data.push([
  iter,
  xl, f(func, xl),
  xu, f(func, xu),
  xr, f(func, xr),
  iter === 1 ? "-" : error
            ]);

    if (f(func, xl) * f(func, xr) < 0) xu = xr;
    else xl = xr;
    prev = xr; iter++;
  }
  return data;
}

function newton(func, x0, es, maxIter, criteria) {
  let data = [], iter = 1, x = x0, error = 100;
  
  while ((criteria === "error" ? error > es : iter <= maxIter)) {
    let fx = f(func, x);
    let d = df(func, x);
    if (Math.abs(d) < 1e-10) throw new Error("Derivative too small");
    
    let next = x - fx / d;
    error = next !== 0 ? Math.abs((next - x) / next) * 100 : 0;
    data.push([iter, x, fx, d, next, error]);
    x = next; iter++;
  }
  return data;
}

function secant(func, xi_1, xi, es, maxIter, criteria) {
  let data = [], iter = 1, xi1, error = 100;
  
  while ((criteria === "error" ? error > es : iter <= maxIter)) {
    let f_prev = f(func, xi_1);
    let f_curr = f(func, xi);

    if (Math.abs(f_curr - f_prev) < 1e-10) {
      throw new Error("Points too close");
    }

    // xi+1
    xi1 = xi - f_curr * (xi - xi_1) / (f_curr - f_prev);

    // error (use from first iteration)
    error = xi1 !== 0 ? Math.abs((xi1 - xi) / xi1) * 100 : 0;

  data.push([iter,xi_1, f_prev,xi, f_curr,xi1,error]);
    // shift values
    xi_1 = xi;
    xi = xi1;

    iter++;
  }
  return data;
}

function fixedPoint(func, x0, es, maxIter, criteria) {
  let data = [], iter = 1, x = x0, next, error = 100;
  
  while ((criteria === "error" ? error > es : iter <= maxIter)) {
    next = f(func, x); //g(x) 
    error = next !== 0 ? Math.abs((next - x) / next) * 100 : 0;
    data.push([iter, x, next, f(func, next), error]);
    x = next; iter++;
  }
  return data;
}

// =============================
// SIMPLIFIED MAIN SOLVER
// =============================
function solve() {
  const results = document.getElementById("results");
  try {
    // Get inputs
    const eq = document.getElementById("equation").value;
    const stopValue = parseFloat(document.getElementById("stopValue").value);
    const criteria = document.querySelector('input[name="criteria"]:checked').value;
    const method = document.getElementById("method").value;
    const es = criteria === "error" ? stopValue : 0;
    const maxIter = criteria === "iterations" ? stopValue : 50;
    
    // Parse function
    let func = parseEquation(eq);

    if (method === "fixedPoint") {
    const gEq = document.getElementById("gEquation").value;
    if (!gEq) throw new Error("Enter g(x)");
     func = parseEquation(gEq);
}
    
    // Get method-specific parameters and call solver
    const config = METHODS_CONFIG[method];
    const params = config.inputs.map(id => +document.getElementById(id).value);
    const data = window[method](func, ...params, es, maxIter, criteria);
    
    if (!data || data.length === 0) throw new Error("No results generated.");
    
    // Extract root and final error
    const last = data[data.length - 1];
    const root = last[config.rootIndex];
    const finalError = typeof last[last.length-1] === 'number' ? last[last.length-1] : '-';
    
    // Generate table
    const tableHtml = `
      <table>
        <thead><tr>${config.headers.map(h => `<th>${h}</th>`).join('')}</tr></thead>
        <tbody>
          ${data.map(row => 
            `<tr>${row.map((val, idx) => 
              `<td>${typeof val === 'number' ? (idx === 0 ? val : val.toFixed(6)) : val}</td>`
            ).join('')}</tr>`
          ).join('')}
        </tbody>
      </table>
    `;
    
    // Display results
    results.innerHTML = `
      <div class="summary">
        <h3>Root: ${root.toFixed(6)}</h3>
        <p>Iterations: ${last[0]} | Final Error: ${typeof finalError === 'number' ? finalError.toFixed(4) + '%' : finalError}</p>
      </div>
      ${tableHtml}
    `;
    results.style.display = "block";
    
  } catch (err) {
    results.innerHTML = `<div class="error">❌ ${err.message}</div>`;
    results.style.display = "block";
  }
}
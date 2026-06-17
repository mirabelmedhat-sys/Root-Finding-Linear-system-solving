// ========================
// GLOBAL CONFIG
// ========================
const EPS = 1e-10; // small tolerance to avoid division issues

// ========================
// GENERATE INPUT MATRIX UI
// ========================
function generateMatrix() {
    const n = +document.getElementById("size").value;
    const container = document.getElementById("matrixInputs");

    let html = "<h3>Enter Coefficients:</h3>";

    for (let i = 0; i < n; i++) {
        html += "<div>";
        for (let j = 0; j < n; j++) {
            html += `<input type="number" id="a${i}${j}" placeholder="a${i}${j}" style="width:60px;">`;
        }
        html += ` = <input type="number" id="b${i}" placeholder="b${i}" style="width:60px;">`;
        html += "</div><br>";
    }

    container.innerHTML = html;
}

// ========================
// READ MATRIX FROM INPUT
// ========================
function getMatrix(n) {
    let A = [], B = [];

    for (let i = 0; i < n; i++) {
        let row = [];
        for (let j = 0; j < n; j++) {
            // default to 0 if empty
            row.push(Number(document.getElementById(`a${i}${j}`).value) || 0);
        }
        A.push(row);
        B.push(Number(document.getElementById(`b${i}`).value) || 0);
    }

    return { A, B };
}

// ========================
// HELPERS
// ========================

// clone matrix (faster than JSON.parse)
function cloneMatrix(mat) {
    return mat.map(row => [...row]);
}

// format numbers safely
function fmt(x) {
    return Number.isFinite(x) ? x.toFixed(6) : "-";
}

// ========================
// RENDER FUNCTIONS
// ========================
function renderMatrix(matrix) {
    return `
        <table>
            ${matrix.map(row =>
                `<tr>${row.map(val => `<td>${fmt(val)}</td>`).join('')}</tr>`
            ).join('')}
        </table>
    `;
}

function renderVector(vec, label) {
    return `
        <table>
            ${vec.map((v, i) =>
                `<tr><td>${label}${i + 1}</td><td>${fmt(v)}</td></tr>`
            ).join('')}
        </table>
    `;
}

// Generic step renderer (used by all methods)
function renderStep(step, index) {
    let html = `<div class="summary"><h4>Step ${index + 1}: ${step.title}</h4>`;

    if (step.matrix) html += renderMatrix(step.matrix);
    if (step.L) html += `<p><strong>L Matrix:</strong></p>` + renderMatrix(step.L);
    if (step.U) html += `<p><strong>U Matrix:</strong></p>` + renderMatrix(step.U);
    if (step.Y) html += renderVector(step.Y, "Y");
    if (step.X) html += renderVector(step.X, "X");

    if (step.value !== undefined) {
        html += `<p><strong>Value:</strong> ${fmt(step.value)}</p>`;
    }

    if (step.formula) {
        html += `<p>${step.formula}</p>`;
    }

    html += `</div>`;
    return html;
}
// ========================
// GAUSS JORDAN (NO PIVOTING - SIMPLE VERSION)
// ========================
function gaussJordan(A, B) {
    const n = A.length;
    let steps = [];

    // create augmented matrix [A | B]
    let M = A.map((row, i) => [...row, B[i]]);

    for (let i = 0; i < n; i++) {

        // check pivot directly (no swapping)
        if (Math.abs(M[i][i]) < 1e-10) {
            throw new Error("Zero pivot encountered.");
        }

        let pivot = M[i][i];

        // normalize pivot row
        for (let j = 0; j <= n; j++) {
            M[i][j] /= pivot;
        }

        steps.push({
            title: `Normalize row ${i + 1}`,
            matrix: M.map(row => [...row])
        });

        // eliminate other rows
        for (let k = 0; k < n; k++) {
            if (k !== i) {
                let factor = M[k][i];

                for (let j = 0; j <= n; j++) {
                    M[k][j] -= factor * M[i][j];
                }

                steps.push({
                    title: `Eliminate row ${k + 1} using row ${i + 1}`,
                    matrix: M.map(row => [...row])
                });
            }
        }
    }

    const solution = M.map(row => row[n]);
    return { solution, steps };
}
// ========================
// FAST DETERMINANT (USING ELIMINATION)
// ========================
function determinant(matrix) {
    let M = cloneMatrix(matrix);
    let det = 1;

    for (let i = 0; i < M.length; i++) {
        if (Math.abs(M[i][i]) < EPS) return 0;

        for (let k = i + 1; k < M.length; k++) {
            let factor = M[k][i] / M[i][i];

            for (let j = i; j < M.length; j++) {
                M[k][j] -= factor * M[i][j];
            }
        }

        det *= M[i][i];
    }

    return det;
}

// ========================
// CRAMER METHOD
// ========================
function cramer(A, B) {
    const n = A.length;
    let steps = [];

    const detA = determinant(A);

    steps.push({
        title: "Determinant of A",
        matrix: A,
        value: detA
    });

    if (Math.abs(detA) < EPS) {
        throw new Error("No unique solution (det A = 0)");
    }

    let result = [];

    for (let i = 0; i < n; i++) {
        let Ai = cloneMatrix(A);

        // replace column i with B
        for (let j = 0; j < n; j++) {
            Ai[j][i] = B[j];
        }

        const detAi = determinant(Ai);

        steps.push({
            title: `Matrix A${i + 1}`,
            matrix: Ai,
            value: detAi
        });

        const xi = detAi / detA;

        steps.push({
            title: `Compute x${i + 1}`,
            formula: `x${i + 1} = ${fmt(detAi)} / ${fmt(detA)}`,
            value: xi
        });

        result.push(xi);
    }

    return { solution: result, steps };
}

// ========================
// LU DECOMPOSITION
// ========================
function luDecomposition(A, B) {
    const n = A.length;

    let L = Array.from({ length: n }, () => Array(n).fill(0));
    let U = Array.from({ length: n }, () => Array(n).fill(0));

    let steps = [];

    // build L and U
    for (let i = 0; i < n; i++) {

        // U matrix
        for (let k = i; k < n; k++) {
            let sum = 0;
            for (let j = 0; j < i; j++) {
                sum += L[i][j] * U[j][k];
            }
            U[i][k] = A[i][k] - sum;
        }

        // L matrix
        for (let k = i; k < n; k++) {
            if (i === k) {
                L[i][i] = 1;
            } else {
                let sum = 0;
                for (let j = 0; j < i; j++) {
                    sum += L[k][j] * U[j][i];
                }

                if (Math.abs(U[i][i]) < EPS) {
                    throw new Error("LU failed (division by zero)");
                }

                L[k][i] = (A[k][i] - sum) / U[i][i];
            }
        }

        steps.push({
            title: `Build L and U (step ${i + 1})`,
            L: cloneMatrix(L),
            U: cloneMatrix(U)
        });
    }

    // forward substitution (LY = B)
    let Y = Array(n).fill(0);

    for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < i; j++) {
            sum += L[i][j] * Y[j];
        }
        Y[i] = B[i] - sum;

        steps.push({
            title: `Solve Y${i + 1}`,
            Y: [...Y]
        });
    }

    // backward substitution (UX = Y)
    let X = Array(n).fill(0);

    for (let i = n - 1; i >= 0; i--) {
        let sum = 0;
        for (let j = i + 1; j < n; j++) {
            sum += U[i][j] * X[j];
        }

        X[i] = (Y[i] - sum) / U[i][i];

        steps.push({
            title: `Solve X${i + 1}`,
            X: [...X]
        });
    }

    return { solution: X, steps };
}

// ========================
// MAIN SOLVER
// ========================
function solve() {
    const n = +document.getElementById("size").value;
    const { A, B } = getMatrix(n);
    const method = document.getElementById("method").value;
    const resultDiv = document.getElementById("result");

    const methods = {
        gauss: gaussJordan,
        cramer: cramer,
        lu: luDecomposition
    };

    try {
        const result = methods[method](A, B);

        const solutionHtml = `
            <div class="summary">
                <h3>Solution:</h3>
                ${result.solution.map((x, i) => `<p>x${i + 1} = ${fmt(x)}</p>`).join("")}
            </div>
        `;

        const stepsHtml = result.steps.map(renderStep).join("");

        resultDiv.innerHTML = solutionHtml + stepsHtml;
        resultDiv.style.display = "block";

    } catch (err) {
        resultDiv.innerHTML = `<div class="error">❌ ${err.message}</div>`;
        resultDiv.style.display = "block";
    }
}
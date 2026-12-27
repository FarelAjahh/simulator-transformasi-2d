"use strict";
const EPS = 1e-10;
// Titik sudut tiap bangun sebagai matriks 2×n: baris 0 = x, baris 1 = y
const BANGUN = {
  F: [
    [0, 1, 1, 2.5, 2.5, 1, 1, 3, 3, 0],
    [0, 0, 2, 2, 3, 3, 4, 4, 5, 5],
  ], // asimetris
  L: [
    [0, 3, 3, 1, 1, 0],
    [0, 0, 1, 1, 4, 4],
  ],
  segitiga: [
    [0, 4, 1],
    [0, 0, 3],
  ],
  persegi: [
    [0, 3, 3, 0],
    [0, 0, 3, 3],
  ],
  panah: [
    [0, 3, 3, 5, 3, 3, 0],
    [1, 1, 0, 2, 4, 3, 3],
  ],
};
let P = BANGUN.F;

/* ===================== ALGORITMA INTI ===================== */

// Perkalian matriks A (m×k) dengan B (k×n): elemen (i,j) = jumlah A[i][t] * B[t][j]
function kali(A, B) {
  if (A[0].length !== B.length) throw new Error("Ukuran matriks tidak cocok");
  const C = [];
  for (let i = 0; i < A.length; i++) {
    C.push([]);
    for (let j = 0; j < B[0].length; j++) {
      let jumlah = 0;
      for (let t = 0; t < B.length; t++) jumlah += A[i][t] * B[t][j];
      C[i].push(jumlah);
    }
  }
  return C;
}

// Determinan 2×2: ad - bc (faktor skala luas; negatif berarti orientasi terbalik)
function determinan(A) {
  return A[0][0] * A[1][1] - A[0][1] * A[1][0];
}

// Eliminasi Gauss (OBE) sampai bentuk eselon baris.
// nKolom = banyak kolom koefisien yang boleh dijadikan pivot (kolom b tidak ikut).
function gauss(M, nKolom) {
  const R = M.map((baris) => baris.slice()); // salin agar M asli tidak berubah
  const skala = Math.max(1, ...M.flat().map(Math.abs));
  const langkah = [{ ket: "Matriks awal", m: R.map((r) => r.slice()) }];
  const catat = (ket) => langkah.push({ ket, m: R.map((r) => r.slice()) });
  let rank = 0;
  for (let k = 0; k < nKolom && rank < R.length; k++) {
    // Cari pivot terbesar di kolom k (mengurangi galat pembulatan)
    let p = rank;
    for (let i = rank + 1; i < R.length; i++)
      if (Math.abs(R[i][k]) > Math.abs(R[p][k])) p = i;
    if (Math.abs(R[p][k]) <= EPS * skala) continue; // kolom nol: tidak ada pivot
    if (p !== rank) {
      // OBE 1: tukar baris
      [R[p], R[rank]] = [R[rank], R[p]];
      catat(`Tukar B${rank + 1} ↔ B${p + 1}`);
    }
    const pivot = R[rank][k];
    if (pivot !== 1) {
      // OBE 2: kalikan skalar tak nol
      R[rank] = R[rank].map((v) => v / pivot);
      catat(`B${rank + 1} ← B${rank + 1} ÷ (${f(pivot)})`);
    }
    for (let i = rank + 1; i < R.length; i++) {
      // OBE 3: jumlahkan kelipatan baris
      const faktor = R[i][k];
      if (faktor === 0) continue;
      R[i] = R[i].map((v, j) => {
        const h = v - faktor * R[rank][j];
        return Math.abs(h) <= EPS * skala ? 0 : h;
      });
      catat(`B${i + 1} ← B${i + 1} − (${f(faktor)}) × B${rank + 1}`);
    }
    rank++;
  }
  return { R, rank, langkah };
}

// SPL Ax = b: eliminasi Gauss pada [A|b], lalu tentukan jenis solusi
function selesaikanSPL(A, b) {
  const g = gauss(
    [
      [...A[0], b[0]],
      [...A[1], b[1]],
    ],
    2,
  );
  const R = g.R,
    rankA = g.rank;
  const tol = EPS * Math.max(1, ...A.flat().map(Math.abs), ...b.map(Math.abs));
  // Inkonsisten: baris koefisien nol tetapi ruas kanan tidak nol
  if (R.slice(rankA).some((r) => Math.abs(r[2]) > tol))
    return {
      ...g,
      jenis: "Tidak ada solusi: titik b berada di luar hasil transformasi.",
    };
  if (rankA === 2) {
    // substitusi balik
    const y = R[1][2] / R[1][1];
    const x = (R[0][2] - R[0][1] * y) / R[0][0];
    return { ...g, jenis: `Solusi tunggal: x = ${f(x)}, y = ${f(y)}` };
  }
  if (rankA === 0)
    return {
      ...g,
      jenis: "Tak hingga solusi: semua titik (x, y) dipetakan ke (0, 0).",
    };
  const [p, q, r] = R[0]; // rank 1: satu variabel bebas t
  const sol =
    Math.abs(p) > tol
      ? `x = ${f(r / p)} − (${f(q / p)})t, y = t`
      : `x = t, y = ${f(r / q)}`;
  return { ...g, jenis: `Tak hingga solusi: ${sol} (t bilangan real)` };
}

// Vektor eigen untuk λ real: selesaikan (A − λI)v = 0, lalu jadikan panjang 1
function vektorEigen(A, l) {
  const r1 = [A[0][0] - l, A[0][1]],
    r2 = [A[1][0], A[1][1] - l];
  const [p, q] = Math.hypot(...r1) >= Math.hypot(...r2) ? r1 : r2;
  let v = [-q, p]; // tegak lurus baris (p, q)
  const n = Math.hypot(...v);
  v = v.map((x) => x / n);
  if (v[0] < -EPS || (Math.abs(v[0]) <= EPS && v[1] < 0)) v = v.map((x) => -x);
  return v;
}

// Nilai eigen dari λ² − tr(A)λ + det(A) = 0; diskriminan menentukan jenis akar
function eigen(A) {
  const [[a, b], [c, d]] = A;
  const tr = a + d,
    D = tr * tr - 4 * determinan(A);
  const s = Math.max(1, ...A.flat().map(Math.abs));
  const tol = EPS * s * s;
  if (D < -tol)
    return {
      jenis: "kompleks",
      re: tr / 2,
      im: Math.sqrt(-D) / 2,
      pasangan: [],
    };
  if (D <= tol) {
    // akar kembar
    const l = tr / 2;
    // A = λI: semua arah invarian, ambil basis standar
    if (Math.abs(b) <= EPS * s && Math.abs(c) <= EPS * s)
      return {
        jenis: "semua",
        pasangan: [
          { l, v: [1, 0] },
          { l, v: [0, 1] },
        ],
      };
    return { jenis: "kembar", pasangan: [{ l, v: vektorEigen(A, l) }] };
  }
  const akar = Math.sqrt(D);
  return {
    jenis: "real",
    pasangan: [(tr + akar) / 2, (tr - akar) / 2].map((l) => ({
      l,
      v: vektorEigen(A, l),
    })),
  };
}

/* ===================== TAMPILAN ===================== */

const $ = (id) => document.getElementById(id);
const f = (x) => String(+x.toFixed(3) || 0);
const vek = (v) => `(${v.map(f).join(", ")})`;
const tabel = (m) =>
  "<table>" +
  m
    .map((r) => "<tr>" + r.map((x) => `<td>${f(x)}</td>`).join("") + "</tr>")
    .join("") +
  "</table>";
const info = (teks, warn) =>
  `<div class="info${warn ? " warn" : ""}">${teks}</div>`;
const angka = (s) => (s.trim() === "" ? NaN : Number(s.replace(",", ".")));

let A = [
    [1, 0],
    [0, 1],
  ],
  tab = 0;
const param = { sudut: 45, sx: 2, sy: 1.5, k: 1 };
const masukan = { bx: "3", by: "2", skalar: "2" };
const namaTab = [
  "Koordinat",
  "Eigen",
  "OBE & Rank",
  "SPL Ax = b",
  "Ruang Vektor",
  "Operasi Dasar",
];

function matriksPreset(p) {
  const t = (param.sudut * Math.PI) / 180;
  const bersih = (x) => (Math.abs(x) < EPS ? 0 : x);
  return {
    id: [
      [1, 0],
      [0, 1],
    ],
    rot: [
      [bersih(Math.cos(t)), bersih(-Math.sin(t))],
      [bersih(Math.sin(t)), bersih(Math.cos(t))],
    ],
    rx: [
      [1, 0],
      [0, -1],
    ],
    ry: [
      [-1, 0],
      [0, 1],
    ],
    yx: [
      [0, 1],
      [1, 0],
    ],
    sc: [
      [param.sx, 0],
      [0, param.sy],
    ],
    sh: [
      [1, param.k],
      [0, 1],
    ],
    sing: [
      [1, 2],
      [0.5, 1],
    ],
  }[p];
}

function isiInput() {
  ["a", "b", "c", "d"].forEach(
    (id, i) => ($(id).value = +A[i >> 1][i % 2].toFixed(6)),
  );
}

function buatSlider() {
  const daftar =
    {
      rot: [["sudut", "Sudut θ (°)", -180, 180, 1]],
      sc: [
        ["sx", "Skala x", -3, 3, 0.1],
        ["sy", "Skala y", -3, 3, 0.1],
      ],
      sh: [["k", "Faktor shear k", -3, 3, 0.1]],
    }[$("preset").value] || [];
  $("sliders").innerHTML = daftar
    .map(
      ([id, nama, min, max, step]) =>
        `<label>${nama}: <output>${param[id]}</output><input type="range" data-p="${id}" min="${min}" max="${max}" step="${step}" value="${param[id]}"></label>`,
    )
    .join("");
}

function gambar(E) {
  const cv = $("kanvas"),
    ctx = cv.getContext("2d"),
    dpr = window.devicePixelRatio || 1;
  const W = cv.clientWidth,
    H = cv.clientHeight;
  cv.width = W * dpr;
  cv.height = H * dpr;
  ctx.scale(dpr, dpr);
  const Q = kali(A, P);
  const maks = Math.max(6, ...[...P.flat(), ...Q.flat()].map(Math.abs)) * 1.1;
  const u = Math.min(W, H) / 2 / maks; // piksel per satuan
  const X = (x) => W / 2 + x * u,
    Y = (y) => H / 2 - y * u;
  const garis = (p, q, warna, tebal = 1) => {
    ctx.strokeStyle = warna;
    ctx.lineWidth = tebal;
    ctx.beginPath();
    ctx.moveTo(X(p[0]), Y(p[1]));
    ctx.lineTo(X(q[0]), Y(q[1]));
    ctx.stroke();
  };
  const panah = (v, warna, label) => {
    garis([0, 0], v, warna, 3);
    ctx.fillStyle = warna;
    ctx.beginPath();
    ctx.arc(X(v[0]), Y(v[1]), 4, 0, 7);
    ctx.fill();
    ctx.fillText(label, X(v[0]) + 6, Y(v[1]) - 6);
  };
  const L = Math.ceil(Math.max(W, H) / 2 / u),
    langkah = Math.max(1, Math.ceil(L / 20));
  ctx.font = "12px system-ui";
  for (let i = -Math.floor(L / langkah) * langkah; i <= L; i += langkah) {
    garis([i, -L], [i, L], "#dde4ee");
    garis([-L, i], [L, i], "#dde4ee");
    ctx.fillStyle = "#44546a";
    if (i) {
      ctx.fillText(i, X(i) - 4, Y(0) + 14);
      ctx.fillText(i, X(0) + 5, Y(i) + 4);
    }
  }
  garis([-L, 0], [L, 0], "#0d1b2a", 1.5);
  garis([0, -L], [0, L], "#0d1b2a", 1.5);
  if ($("grid").checked)
    for (let i = -8; i <= 8; i++)
      for (const seg of [
        [
          [i, i],
          [-8, 8],
        ],
        [
          [-8, 8],
          [i, i],
        ],
      ]) {
        const T = kali(A, seg);
        garis([T[0][0], T[1][0]], [T[0][1], T[1][1]], "#8fb3ee");
      }
  const bentuk = (m, warna, putus) => {
    ctx.setLineDash(putus ? [6, 5] : []);
    ctx.strokeStyle = warna;
    ctx.lineWidth = 2.5;
    ctx.beginPath();
    m[0].forEach((x, i) => ctx.lineTo(X(x), Y(m[1][i])));
    ctx.closePath();
    ctx.stroke();
    if (!putus) {
      ctx.fillStyle = "rgba(11,87,208,.18)";
      ctx.fill();
    }
    ctx.setLineDash([]);
  };
  bentuk(P, "#64748b", true);
  bentuk(Q, "#0b57d0", false);
  if ($("basis").checked) {
    // Kolom matriks A adalah bayangan vektor basis e1 dan e2
    const B = kali(A, [
      [1, 0],
      [0, 1],
    ]);
    panah([B[0][0], B[1][0]], "#7e22ce", "A·e1");
    panah([B[0][1], B[1][1]], "#be185d", "A·e2");
    garis([0, 0], [1, 0], "#000", 1.5);
    garis([0, 0], [0, 1], "#000", 1.5);
    ctx.fillStyle = "#000";
    ctx.fillText("e1", X(1), Y(0) - 6);
    ctx.fillText("e2", X(0) - 18, Y(1));
  }
  ($("eig").checked ? E.pasangan : []).forEach(({ l, v }, i) => {
    const warna = i ? "#0f766e" : "#c2410c";
    ctx.setLineDash([2, 5]);
    garis([-L * v[0] * 2, -L * v[1] * 2], [L * v[0] * 2, L * v[1] * 2], warna);
    ctx.setLineDash([]);
    const Av = kali(A, [[v[0]], [v[1]]]);
    panah([Av[0][0], Av[1][0]], warna, "A·v" + (i + 1));
    panah(v, warna, "v" + (i + 1));
  });
}

function htmlEigen(E) {
  const [[a, b], [c, d]] = A;
  let h = `<h3>Persamaan karakteristik</h3><p>λ² − (${f(a + d)})λ + (${f(determinan(A))}) = 0</p>`;
  if (E.jenis === "kompleks") {
    const { re, im } = E;
    // v = (b, λ − a). Hitung A·v dan λ·v, bagian real dan imajiner terpisah
    const vr = [b, re - a],
      vi = [0, im];
    const Avr = kali(A, [[vr[0]], [vr[1]]]).flat(),
      Avi = kali(A, [[vi[0]], [vi[1]]]).flat();
    const Lr = vr.map((x, i) => re * x - im * vi[i]),
      Li = vr.map((x, i) => im * x + re * vi[i]);
    const z = (r, i) => `${f(r)} ${i < 0 ? "−" : "+"} ${f(Math.abs(i))}i`;
    h += info(
      `Nilai eigen kompleks: λ = ${f(re)} ± ${f(im)}i. Tidak ada arah real yang tetap (contoh: rotasi murni), sehingga garis eigen tidak digambar.`,
      true,
    );
    h += `<p>Untuk λ = ${z(re, im)}: v = (${f(b)}, ${z(re - a, im)})<br>A·v = (${z(Avr[0], Avi[0])}, ${z(Avr[1], Avi[1])})<br>λ·v = (${z(Lr[0], Li[0])}, ${z(Lr[1], Li[1])})</p><p>Pasangan kedua adalah konjugatnya.</p>`;
    return h;
  }
  if (E.jenis === "semua")
    h += info(
      "A = λI: setiap vektor tak nol adalah vektor eigen. Ditampilkan basis e1 dan e2.",
    );
  if (E.jenis === "kembar")
    h += info(
      "Nilai eigen kembar dengan hanya satu arah vektor eigen bebas linier.",
      true,
    );
  E.pasangan.forEach(({ l, v }, i) => {
    const Av = kali(A, [[v[0]], [v[1]]]).flat(),
      lv = v.map((x) => l * x);
    const galat = Math.hypot(Av[0] - lv[0], Av[1] - lv[1]);
    h += `<h3>λ${i + 1} = ${f(l)}</h3><p>v${i + 1} = ${vek(v)}<br>A·v = ${vek(Av)}<br>λ·v = ${vek(lv)}<br>Selisih ‖A·v − λv‖ = ${galat.toExponential(2)} ${galat < 1e-6 * Math.max(1, Math.abs(l)) ? "✔ A·v ≈ λv" : "✘ periksa ketelitian"}</p>`;
  });
  return h;
}

function htmlTab(E) {
  if (tab === 0) {
    const Q = kali(A, P);
    return (
      `<h3>P′ = A × P</h3><table><tr><th>Titik</th><th>x</th><th>y</th><th>x′</th><th>y′</th></tr>` +
      P[0]
        .map(
          (x, i) =>
            `<tr><td>${i + 1}</td><td>${f(x)}</td><td>${f(P[1][i])}</td><td>${f(Q[0][i])}</td><td>${f(Q[1][i])}</td></tr>`,
        )
        .join("") +
      "</table>"
    );
  }
  if (tab === 1) return htmlEigen(E);
  const langkahHtml = (g) =>
    g.langkah.map((s) => `<h3>${s.ket}</h3>${tabel(s.m)}`).join("");
  if (tab === 2) {
    const g = gauss(A, 2);
    return (
      info(
        `Rank = ${g.rank}: ${["hasil kolaps ke titik (0, 0)", "hasil kolaps ke garis 1D", "hasil tetap bidang 2D"][g.rank]}.`,
        g.rank < 2,
      ) + langkahHtml(g)
    );
  }
  if (tab === 3) {
    const bx = angka(masukan.bx),
      by = angka(masukan.by);
    const form = `<p>b = (<input data-m="bx" size="6" value="${masukan.bx}">, <input data-m="by" size="6" value="${masukan.by}">)</p>`;
    if (!isFinite(bx) || !isFinite(by))
      return form + info("Isi bx dan by dengan angka.", true);
    const s = selesaikanSPL(A, [bx, by]);
    return form + info(s.jenis, s.rank < 2) + langkahHtml(s);
  }
  if (tab === 4) {
    const e1 = kali(A, [[1], [0]]).flat(),
      e2 = kali(A, [[0], [1]]).flat(),
      r = gauss(A, 2).rank;
    return (
      `<p>A·e1 = ${vek(e1)} (kolom 1)<br>A·e2 = ${vek(e2)} (kolom 2)<br>A(x, y) = x·${vek(e1)} + y·${vek(e2)}</p>` +
      info(
        r === 2
          ? "Kolom-kolom A bebas linier, span = seluruh bidang (basis R²)."
          : `Kolom-kolom A bergantung linier, span = ${r ? "sebuah garis" : "titik (0, 0)"}.`,
        r < 2,
      ) +
      "<p>Centang “Tampilkan grid” untuk melihat perubahan span.</p>"
    );
  }
  const k = angka(masukan.skalar);
  const form = `<p>Skalar k = <input data-m="skalar" size="6" value="${masukan.skalar}"></p>`;
  if (!isFinite(k)) return form + info("Isi k dengan angka.", true);
  const T = [
    [A[0][0], A[1][0]],
    [A[0][1], A[1][1]],
  ];
  return (
    form +
    `<h3>Aᵀ (transpose)</h3>${tabel(T)}<h3>A + Aᵀ (penjumlahan)</h3>${tabel(A.map((r, i) => r.map((v, j) => v + T[i][j])))}<h3>kA (perkalian skalar)</h3>${tabel(A.map((r) => r.map((v) => k * v)))}`
  );
}

function render() {
  const det = determinan(A),
    E = eigen(A);
  const singular = gauss(A, 2).rank < 2;
  $("ringkas").innerHTML =
    info(
      `<b>det(A) = ${f(det)}</b>. ` +
        (singular
          ? "Singular: bangun kolaps menjadi garis atau titik, A tidak punya invers."
          : `Luas menjadi ${f(Math.abs(det))} kali. ${det < 0 ? "Orientasi terbalik (cermin)." : "Orientasi tetap."}`),
      singular,
    ) +
    (E.jenis === "kompleks"
      ? info(
          "Nilai eigen kompleks: tidak ada arah invarian real. Lihat tab Eigen.",
          true,
        )
      : "");
  $("tabs").innerHTML = namaTab
    .map(
      (n, i) =>
        `<button role="tab" data-t="${i}" aria-selected="${i === tab}">${n}</button>`,
    )
    .join("");
  $("isi").innerHTML = htmlTab(E);
  gambar(E);
}

/* ===================== INTERAKSI ===================== */

$("preset").onchange = () => {
  const p = $("preset").value;
  if (p !== "custom") {
    A = matriksPreset(p);
    isiInput();
  }
  $("galat").innerHTML = "";
  buatSlider();
  render();
};
$("sliders").oninput = (e) => {
  param[e.target.dataset.p] = +e.target.value;
  e.target.previousElementSibling.value = e.target.value;
  A = matriksPreset($("preset").value);
  isiInput();
  $("galat").innerHTML = "";
  render();
};
["a", "b", "c", "d"].forEach(
  (id) =>
    ($(id).oninput = () => {
      const n = ["a", "b", "c", "d"].map((i) => angka($(i).value));
      $("preset").value = "custom";
      buatSlider();
      if (!n.every((x) => isFinite(x) && Math.abs(x) <= 1000)) {
        $("galat").innerHTML = info(
          "Isi keempat elemen dengan angka antara −1000 dan 1000.",
          true,
        );
        return;
      }
      $("galat").innerHTML = "";
      A = [
        [n[0], n[1]],
        [n[2], n[3]],
      ];
      render();
    }),
);
$("tabs").onclick = (e) => {
  if (e.target.dataset.t) {
    tab = +e.target.dataset.t;
    render();
  }
};
$("isi").onchange = (e) => {
  if (e.target.dataset.m) {
    masukan[e.target.dataset.m] = e.target.value;
    render();
  }
};
$("grid").onchange = $("basis").onchange = $("eig").onchange = render;
$("bangun").onchange = () => {
  P = BANGUN[$("bangun").value];
  render();
};
$("reset").onclick = () => {
  Object.assign(param, { sudut: 45, sx: 2, sy: 1.5, k: 1 });
  $("preset").value = "id";
  $("grid").checked = false;
  $("basis").checked = $("eig").checked = true;
  $("bangun").value = "F";
  P = BANGUN.F;
  tab = 0;
  Object.assign(masukan, { bx: "3", by: "2", skalar: "2" });
  $("preset").onchange();
};
window.onresize = render;
isiInput();
render();

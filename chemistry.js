/* 화학 자료와 배치 계산. 좌표 단위는 Å. Babylon.js 에 의존하지 않는 순수 계산이라 Node 에서도 점검할 수 있다.
 *
 * 분자 구조: NIST CCCBDB 실험 직교 좌표(소수 넷째 자리)
 * 생성 엔탈피 ΔfH°(298.15 K, 기체): 같은 CCCBDB 쪽의 값(CODATA · Gurvich · Ruscic 2006)
 *
 * 원본(물 생성 · 암모니아 합성)은 반응마다 분자 위치·회전·우회 변위를 손으로 정했다.
 * 여기서는 반응식과 원자 대응만 적으면 나머지를 계산한다.
 *  1) 반응물 배치: 분자를 주축(가장 길게 퍼진 방향)이 가로로 오게 돌려 한 줄(많으면 두 줄)로 늘어놓는다.
 *  2) 생성물 배치: 생성물 분자마다 '구성 원자들이 반응물에서 있던 자리'에 가장 잘 겹치는 회전·위치를
 *     호른(Horn)의 사원수 방법으로 구한다(최소 이동). 그다음 분자끼리 겹치지 않게 떼어 놓는다.
 *  3) 우회 변위: 직선으로 옮기면 서로 뚫고 지나가는 원자 쌍을 찾아 옆으로 비켜 가게 한다.
 */
const Chemistry = (() => {
  const radians = d => d * Math.PI / 180;
  const circled = ["", "①", "②", "③", "④", "⑤", "⑥", "⑦", "⑧", "⑨", "⑩",
    "⑪", "⑫", "⑬", "⑭", "⑮", "⑯", "⑰", "⑱", "⑲", "⑳"];
  const numberTag = n => circled[n] || "〔" + n + "〕";
  const atomLabel = id => id.replace(/(\d+)$/, (_, n) => numberTag(Number(n)));

  // ── 작은 벡터 도구
  const V = {
    add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
    sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
    scale: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
    dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
    cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
    len: a => Math.hypot(a[0], a[1], a[2]),
    norm: a => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; },
    lerp: (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t],
    mean: ps => { const s = [0, 0, 0]; for (const p of ps) { s[0] += p[0]; s[1] += p[1]; s[2] += p[2]; } return V.scale(s, 1 / ps.length); },
  };
  // 사원수 (w, x, y, z) 로 벡터 회전
  function qrot(q, v) {
    const [w, x, y, z] = q, [vx, vy, vz] = v;
    const tx = 2 * (y * vz - z * vy), ty = 2 * (z * vx - x * vz), tz = 2 * (x * vy - y * vx);
    return [vx + w * tx + y * tz - z * ty, vy + w * ty + z * tx - x * tz, vz + w * tz + x * ty - y * tx];
  }
  const qmul = (a, b) => [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
    a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]];
  const qaxis = (axis, deg) => { const h = radians(deg) / 2, s = Math.sin(h), n = V.norm(axis); return [Math.cos(h), n[0] * s, n[1] * s, n[2] * s]; };

  // 대칭 행렬의 고윳값·고유벡터 (야코비 회전) — 3×3 주축, 4×4 호른 방법에 쓴다
  function jacobi(A) {
    const n = A.length, a = A.map(r => r.slice()), v = A.map((_, i) => A.map((__, j) => (i === j ? 1 : 0)));
    for (let sweep = 0; sweep < 60; sweep++) {
      let off = 0;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
      if (off < 1e-20) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(a[p][q]) < 1e-15) continue;
        const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
        for (let k = 0; k < n; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
        for (let k = 0; k < n; k++) { const vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
      }
    }
    return { values: a.map((r, i) => r[i]), vectors: a.map((_, j) => v.map(r => r[j])) };   // vectors[j] = j번째 고유벡터
  }

  // 호른의 방법: 점 A(무게중심 0)를 B(무게중심 0)에 가장 잘 겹치는 회전 사원수
  function bestRotation(A, B) {
    let Sxx = 0, Sxy = 0, Sxz = 0, Syx = 0, Syy = 0, Syz = 0, Szx = 0, Szy = 0, Szz = 0;
    A.forEach((a, i) => { const b = B[i];
      Sxx += a[0] * b[0]; Sxy += a[0] * b[1]; Sxz += a[0] * b[2]; Syx += a[1] * b[0]; Syy += a[1] * b[1];
      Syz += a[1] * b[2]; Szx += a[2] * b[0]; Szy += a[2] * b[1]; Szz += a[2] * b[2]; });
    const N = [[Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
      [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
      [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
      [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz]];
    const { values, vectors } = jacobi(N);
    let k = 0; for (let i = 1; i < 4; i++) if (values[i] > values[k]) k = i;
    const q = vectors[k], l = Math.hypot(...q);
    return q.map(x => x / l);
  }

  // ── 원소 (색은 원본 팔레트를 잇고, 구 반지름은 보기 좋게 조절한 값)
  const elements = {
    H: { name: "수소", color: "#edf2ed", radius: 0.225, number: 1 },
    C: { name: "탄소", color: "#7c8a8e", radius: 0.335, number: 6 },
    N: { name: "질소", color: "#659ee9", radius: 0.331, number: 7 },
    O: { name: "산소", color: "#ee795b", radius: 0.343, number: 8 },
    F: { name: "플루오린", color: "#a9e39c", radius: 0.30, number: 9 },
    S: { name: "황", color: "#e8c547", radius: 0.42, number: 16 },
    Cl: { name: "염소", color: "#5fc46c", radius: 0.41, number: 17 },
    I: { name: "아이오딘", color: "#9b62d6", radius: 0.48, number: 53 },
  };

  // ── 분자 (CCCBDB 실험 직교 좌표). bonds: [i, j, 결합 차수]. 공명 구조의 평균 결합은 1.5 · 4/3
  //    Hf: ΔfH°(298.15 K) kJ/mol, ref: 그 값의 출처(CCCBDB 표기), cas: CCCBDB 페이지 번호
  const T = 4 / 3;
  const species = {
    H2: { name: "수소", formula: "H₂", elements: ["H", "H"], xyz: [[0, 0, 0], [0, 0, 0.7414]], bonds: [[0, 1, 1]], shape: "직선형", Hf: 0, ref: "CODATA", cas: "1333740" },
    O2: { name: "산소", formula: "O₂", elements: ["O", "O"], xyz: [[0, 0, 0], [0, 0, 1.2075]], bonds: [[0, 1, 2]], shape: "직선형", Hf: 0, ref: "CODATA", cas: "7782447" },
    N2: { name: "질소", formula: "N₂", elements: ["N", "N"], xyz: [[0, 0, 0.5488], [0, 0, -0.5488]], bonds: [[0, 1, 3]], shape: "직선형", Hf: 0, ref: "CODATA", cas: "7727379" },
    Cl2: { name: "염소", formula: "Cl₂", elements: ["Cl", "Cl"], xyz: [[0, 0, 0], [0, 0, 1.9879]], bonds: [[0, 1, 1]], shape: "직선형", Hf: 0, ref: "CODATA", cas: "7782505" },
    HCl: { name: "염화 수소", formula: "HCl", elements: ["Cl", "H"], xyz: [[0, 0, 0], [0, 0, 1.2746]], bonds: [[0, 1, 1]], shape: "직선형", Hf: -92.31, ref: "CODATA", cas: "7647010" },
    CO: { name: "일산화 탄소", formula: "CO", elements: ["C", "O"], xyz: [[0, 0, 0], [0, 0, 1.1282]], bonds: [[0, 1, 3]], shape: "직선형", Hf: -110.53, ref: "CODATA", cas: "630080" },
    NO: { name: "일산화 질소", formula: "NO", elements: ["N", "O"], xyz: [[0, 0, 1.1508], [0, 0, 0]], bonds: [[0, 1, 2]], shape: "직선형", Hf: 91.04, ref: "Ruscic 2006", cas: "10102439", radical: true },
    H2O: { name: "물", formula: "H₂O", elements: ["O", "H", "H"], xyz: [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]],
      bonds: [[0, 1, 1], [0, 2, 1]], shape: "굽은형", angle: [1, 0, 2], Hf: -241.81, ref: "Ruscic 2006", cas: "7732185" },
    NH3: { name: "암모니아", formula: "NH₃", elements: ["N", "H", "H", "H"], xyz: [[0, 0, 0], [0, -0.9377, -0.3816], [0.8121, 0.4689, -0.3816], [-0.8121, 0.4689, -0.3816]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1]], shape: "삼각뿔형", angle: [1, 0, 2], Hf: -45.94, ref: "CODATA", cas: "7664417" },
    CH4: { name: "메테인", formula: "CH₄", elements: ["C", "H", "H", "H", "H"],
      xyz: [[0, 0, 0], [0.6276, 0.6276, 0.6276], [0.6276, -0.6276, -0.6276], [-0.6276, 0.6276, -0.6276], [-0.6276, -0.6276, 0.6276]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]], shape: "정사면체형", angle: [1, 0, 2], Hf: -74.6, ref: "Gurvich", cas: "74828" },
    CO2: { name: "이산화 탄소", formula: "CO₂", elements: ["C", "O", "O"], xyz: [[0, 0, 0], [0, 0, 1.1621], [0, 0, -1.1621]],
      bonds: [[0, 1, 2], [0, 2, 2]], shape: "직선형", angle: [1, 0, 2], Hf: -393.51, ref: "CODATA", cas: "124389" },
    NO2: { name: "이산화 질소", formula: "NO₂", elements: ["N", "O", "O"], xyz: [[0, 0, 0], [0, 1.0989, 0.4653], [0, -1.0989, 0.4653]],
      bonds: [[0, 1, 1.5], [0, 2, 1.5]], shape: "굽은형", angle: [1, 0, 2], Hf: 33.97, ref: "Ruscic 2006", cas: "10102440", radical: true },
    N2O4: { name: "사산화 이질소", formula: "N₂O₄", elements: ["N", "N", "O", "O", "O", "O"],
      xyz: [[0, 0, 0], [-1.782, 0, 0], [0.4516, 1.101, 0], [0.4516, -1.101, 0], [-2.2336, 1.101, 0], [-2.2336, -1.101, 0]],
      bonds: [[0, 1, 1], [0, 2, 1.5], [0, 3, 1.5], [1, 4, 1.5], [1, 5, 1.5]], shape: "평면형", angle: [2, 0, 3], Hf: 11.11, ref: "Gurvich", cas: "10544726" },
    O3: { name: "오존", formula: "O₃", elements: ["O", "O", "O"], xyz: [[0, 0, 0], [0, 1.0885, 0.6697], [0, -1.0885, 0.6697]],
      bonds: [[0, 1, 1.5], [0, 2, 1.5]], shape: "굽은형", angle: [1, 0, 2], Hf: 141.8, ref: "Gurvich", cas: "10028156" },
    SO2: { name: "이산화 황", formula: "SO₂", elements: ["S", "O", "O"], xyz: [[0, 0, 0], [0, 1.2371, 0.7215], [0, -1.2371, 0.7215]],
      bonds: [[0, 1, 1.5], [0, 2, 1.5]], shape: "굽은형", angle: [1, 0, 2], Hf: -296.81, ref: "CODATA", cas: "7446095" },
    SO3: { name: "삼산화 황", formula: "SO₃", elements: ["S", "O", "O", "O"], xyz: [[0, 0, 0], [0, 1.4175, 0], [1.2276, -0.7088, 0], [-1.2276, -0.7088, 0]],
      bonds: [[0, 1, T], [0, 2, T], [0, 3, T]], shape: "평면 삼각형", angle: [1, 0, 2], Hf: -395.9, ref: "Gurvich", cas: "7446119" },
    H2O2: { name: "과산화 수소", formula: "H₂O₂", elements: ["O", "O", "H", "H"], xyz: [[0, 0.7375, -0.0528], [0, -0.7375, -0.0528], [0.819, 0.817, 0.422], [-0.819, -0.817, 0.422]],
      bonds: [[0, 1, 1], [0, 2, 1], [1, 3, 1]], shape: "비평면 사슬", angle: [2, 0, 1], dihedral: [2, 0, 1, 3], Hf: -135.77, ref: "Ruscic 2006", cas: "7722841" },
    C2H4: { name: "에텐", formula: "C₂H₄", elements: ["C", "C", "H", "H", "H", "H"],
      xyz: [[0, 0, 0.6695], [0, 0, -0.6695], [0, 0.9289, 1.2321], [0, -0.9289, 1.2321], [0, 0.9289, -1.2321], [0, -0.9289, -1.2321]],
      bonds: [[0, 1, 2], [0, 2, 1], [0, 3, 1], [1, 4, 1], [1, 5, 1]], shape: "평면형", angle: [2, 0, 3], Hf: 52.4, ref: "Gurvich", cas: "74851" },
    C2H6: { name: "에테인", formula: "C₂H₆", elements: ["C", "C", "H", "H", "H", "H", "H", "H"],
      xyz: [[0, 0, 0.768], [0, 0, -0.768], [-1.0192, 0, 1.1573], [0.5096, 0.8826, 1.1573], [0.5096, -0.8826, 1.1573], [1.0192, 0, -1.1573], [-0.5096, -0.8826, -1.1573], [-0.5096, 0.8826, -1.1573]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], [1, 5, 1], [1, 6, 1], [1, 7, 1]], shape: "엇갈린형 (탄소마다 사면체)", angle: [2, 0, 3], Hf: -84.0, ref: "Gurvich", cas: "74840" },
    C2H2: { name: "에타인(아세틸렌)", formula: "C₂H₂", elements: ["C", "C", "H", "H"], xyz: [[0, 0, 0.6013], [0, 0, -0.6013], [0, 0, 1.6644], [0, 0, -1.6644]],
      bonds: [[0, 1, 3], [0, 2, 1], [1, 3, 1]], shape: "직선형", angle: [2, 0, 1], Hf: 227.4, ref: "Gurvich", cas: "74862" },
  };

  Object.assign(species, {
    HF: { name: "플루오린화 수소", formula: "HF", elements: ["F", "H"], xyz: [[0, 0, 0], [0, 0, 0.9168]], bonds: [[0, 1, 1]], shape: "직선형", Hf: -273.3, ref: "CODATA", cas: "7664393" },
    F2: { name: "플루오린", formula: "F₂", elements: ["F", "F"], xyz: [[0, 0, 0], [0, 0, 1.4119]], bonds: [[0, 1, 1]], shape: "직선형", Hf: 0, ref: "CODATA", cas: "7782414" },
    HI: { name: "아이오딘화 수소", formula: "HI", elements: ["I", "H"], xyz: [[0, 0, 0], [0, 0, 1.6092]], bonds: [[0, 1, 1]], shape: "직선형", Hf: 26.5, ref: "CODATA", cas: "10034852" },
    I2: { name: "아이오딘", formula: "I₂", elements: ["I", "I"], xyz: [[0, 0, 0], [0, 0, 2.6655]], bonds: [[0, 1, 1]], shape: "직선형", Hf: 62.42, ref: "Gurvich", cas: "7553562" },
    H2S: { name: "황화 수소", formula: "H₂S", elements: ["S", "H", "H"], xyz: [[0, 0, 0.103], [0, 0.9616, -0.8239], [0, -0.9616, -0.8239]],
      bonds: [[0, 1, 1], [0, 2, 1]], shape: "굽은형", angle: [1, 0, 2], Hf: -20.6, ref: "CODATA", cas: "7783064" },
    CH3OH: { name: "메탄올", formula: "CH₃OH", elements: ["C", "O", "H", "H", "H", "H"],
      xyz: [[-0.0503, 0.6685, 0], [-0.0503, -0.7585, 0], [-1.0807, 1.0417, 0], [0.465, 1.0417, 0.8924], [0.465, 1.0417, -0.8924], [0.8544, -1.0677, 0]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], [1, 5, 1]], shape: "탄소 사면체 · 산소 굽은형", angle: [0, 1, 5], Hf: -201.0, ref: "Gurvich", cas: "67561" },
    CH3Cl: { name: "클로로메테인", formula: "CH₃Cl", elements: ["C", "Cl", "H", "H", "H"],
      xyz: [[0, 0, -1.1282], [0, 0, 0.6572], [0, 1.0357, -1.4679], [0.8969, -0.5179, -1.4679], [-0.8969, -0.5179, -1.4679]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]], shape: "사면체형", angle: [2, 0, 1], Hf: -81.87, ref: "Gurvich", cas: "74873" },
    C3H8: { name: "프로페인", formula: "C₃H₈", elements: ["C", "C", "C", "H", "H", "H", "H", "H", "H", "H", "H"],
      xyz: [[0, 0.5863, 0], [-1.2681, -0.2626, 0], [1.2681, -0.2626, 0], [0, 1.2449, 0.876], [-0.0003, 1.2453, -0.8758], [-2.1576, 0.3742, 0], [2.1576, 0.3743, 0],
        [-1.3271, -0.9014, 0.88], [-1.3271, -0.9014, -0.88], [1.3271, -0.9014, -0.88], [1.3272, -0.9014, 0.88]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], [1, 5, 1], [1, 7, 1], [1, 8, 1], [2, 6, 1], [2, 9, 1], [2, 10, 1]],
      shape: "굽은 사슬 (탄소마다 사면체)", angle: [1, 0, 2], Hf: -104.7, ref: "TRC", cas: "74986" },
    C2H5OH: { name: "에탄올", formula: "C₂H₅OH", elements: ["C", "C", "O", "H", "H", "H", "H", "H", "H"],
      xyz: [[1.1879, -0.3829, 0], [0, 0.5526, 0], [-1.1867, -0.2472, 0], [-1.9237, 0.385, 0], [2.0985, 0.2306, 0], [1.1184, -1.0093, 0.8869], [1.1184, -1.0093, -0.8869], [-0.0227, 1.1812, 0.8852], [-0.0227, 1.1812, -0.8852]],
      bonds: [[0, 1, 1], [0, 4, 1], [0, 5, 1], [0, 6, 1], [1, 2, 1], [1, 7, 1], [1, 8, 1], [2, 3, 1]],
      shape: "탄소 사면체 · 산소 굽은형", angle: [1, 2, 3], Hf: -234.8, ref: "Gurvich", cas: "64175" },
    C2H5Cl: { name: "클로로에테인", formula: "C₂H₅Cl", elements: ["C", "C", "H", "H", "H", "Cl", "H", "H"],
      xyz: [[1.5949, -0.3563, 0], [0.4757, 0.6568, -0.0004], [2.5527, 0.1648, 0], [1.5351, -0.9919, -0.8828], [1.5347, -0.9917, 0.8828], [-1.1206, -0.1505, -0.0005], [0.5089, 1.2945, -0.879], [0.4949, 1.2796, 0.8893]],
      bonds: [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], [1, 5, 1], [1, 6, 1], [1, 7, 1]], shape: "탄소마다 사면체", angle: [0, 1, 5], Hf: -112.3, ref: "TRC", cas: "75003" },
  });

  // ── 반응. 원자 번호(id)가 같으면 같은 원자 — 반응 전후 어느 분자에 있는지를 적는다
  //    ids 순서는 위 분자 템플릿의 원자 순서와 같다
  const reactions = {
    water: { name: "물 생성", group: "합성", arrow: "→",
      reactants: [["H2", ["H1", "H2"]], ["H2", ["H3", "H4"]], ["O2", ["O1", "O2"]]],
      products: [["H2O", ["O1", "H1", "H3"]], ["H2O", ["O2", "H2", "H4"]]],
      note: "수소가 산소와 결합해 물이 된다. 수소 기체가 타는 반응이다." },
    ammonia: { name: "암모니아 합성", group: "합성", arrow: "⇌",
      reactants: [["N2", ["N1", "N2"]], ["H2", ["H1", "H2"]], ["H2", ["H3", "H4"]], ["H2", ["H5", "H6"]]],
      products: [["NH3", ["N1", "H1", "H3", "H5"]], ["NH3", ["N2", "H2", "H4", "H6"]]],
      note: "하버-보슈법. 철 촉매, 높은 온도와 압력에서 일어나는 가역 반응이다. N≡N 삼중 결합을 끊는 것이 어렵다." },
    hcl: { name: "염화 수소 생성", group: "합성", arrow: "→",
      reactants: [["H2", ["H1", "H2"]], ["Cl2", ["Cl1", "Cl2"]]],
      products: [["HCl", ["Cl1", "H1"]], ["HCl", ["Cl2", "H2"]]],
      note: "수소와 염소 혼합 기체에 빛을 쪼이면 연쇄 반응으로 폭발적으로 반응한다." },
    hydrogenation: { name: "에텐 수소 첨가", group: "유기 반응", arrow: "→",
      reactants: [["C2H4", ["C1", "C2", "H1", "H2", "H3", "H4"]], ["H2", ["H5", "H6"]]],
      products: [["C2H6", ["C1", "C2", "H1", "H2", "H5", "H3", "H6", "H4"]]],
      note: "니켈·백금 같은 금속 촉매에서 C=C 이중 결합에 수소가 더해져 C–C 단일 결합이 된다. 평면형 → 탄소마다 사면체형." },
    methane: { name: "메테인 연소", group: "연소", arrow: "→",
      reactants: [["CH4", ["C1", "H1", "H2", "H3", "H4"]], ["O2", ["O1", "O2"]], ["O2", ["O3", "O4"]]],
      products: [["CO2", ["C1", "O1", "O3"]], ["H2O", ["O2", "H1", "H2"]], ["H2O", ["O4", "H3", "H4"]]],
      note: "천연가스(주성분 메테인)가 탈 때의 반응이다. 탄소는 이산화 탄소로, 수소는 물로 간다." },
    acetylene: { name: "에타인 연소", group: "연소", arrow: "→",
      reactants: [["C2H2", ["C1", "C2", "H1", "H2"]], ["C2H2", ["C3", "C4", "H3", "H4"]],
        ["O2", ["O1", "O2"]], ["O2", ["O3", "O4"]], ["O2", ["O5", "O6"]], ["O2", ["O7", "O8"]], ["O2", ["O9", "O10"]]],
      products: [["CO2", ["C1", "O1", "O3"]], ["CO2", ["C2", "O2", "O5"]], ["CO2", ["C3", "O6", "O8"]], ["CO2", ["C4", "O7", "O9"]],
        ["H2O", ["O4", "H1", "H2"]], ["H2O", ["O10", "H3", "H4"]]],
      note: "아세틸렌(에타인)이 산소 속에서 타는 반응으로, 용접·절단에 쓰는 매우 뜨거운 불꽃을 만든다." },
    co: { name: "일산화 탄소 연소", group: "연소", arrow: "→",
      reactants: [["CO", ["C1", "O1"]], ["CO", ["C2", "O2"]], ["O2", ["O3", "O4"]]],
      products: [["CO2", ["C1", "O1", "O3"]], ["CO2", ["C2", "O2", "O4"]]],
      note: "불완전 연소로 생긴 일산화 탄소가 다시 타서 이산화 탄소가 된다." },
    peroxide: { name: "과산화 수소 분해", group: "분해", arrow: "→",
      reactants: [["H2O2", ["O1", "O2", "H1", "H2"]], ["H2O2", ["O3", "O4", "H3", "H4"]]],
      products: [["H2O", ["O1", "H1", "H2"]], ["H2O", ["O4", "H3", "H4"]], ["O2", ["O2", "O3"]]],
      note: "이산화 망가니즈(MnO₂) 같은 촉매를 넣으면 빠르게 분해되어 산소가 나온다. 여기서는 모두 기체로 계산했다." },
    ozone: { name: "오존 분해", group: "분해", arrow: "→",
      reactants: [["O3", ["O1", "O2", "O3"]], ["O3", ["O4", "O5", "O6"]]],
      products: [["O2", ["O1", "O2"]], ["O2", ["O3", "O5"]], ["O2", ["O4", "O6"]]],
      note: "오존은 산소의 동소체로, 산소 분자보다 불안정해 산소로 바뀌려는 경향이 있다." },
    no: { name: "일산화 질소 산화", group: "대기", arrow: "→",
      reactants: [["NO", ["N1", "O1"]], ["NO", ["N2", "O2"]], ["O2", ["O3", "O4"]]],
      products: [["NO2", ["N1", "O1", "O3"]], ["NO2", ["N2", "O2", "O4"]]],
      note: "자동차 배기가스 속 무색의 NO 가 공기 중에서 적갈색의 NO₂ 가 된다(대기 오염, 광화학 스모그)." },
    dimer: { name: "이산화 질소 이량화", group: "대기", arrow: "⇌",
      reactants: [["NO2", ["N1", "O1", "O2"]], ["NO2", ["N2", "O3", "O4"]]],
      products: [["N2O4", ["N1", "N2", "O1", "O2", "O3", "O4"]]],
      note: "적갈색 NO₂ 와 무색 N₂O₄ 의 평형. 정반응이 발열이라 온도를 낮추면 N₂O₄ 쪽으로 이동해 색이 옅어진다(르샤틀리에 원리)." },
    so2: { name: "이산화 황 산화 (접촉법)", group: "공업", arrow: "⇌",
      reactants: [["SO2", ["S1", "O1", "O2"]], ["SO2", ["S2", "O3", "O4"]], ["O2", ["O5", "O6"]]],
      products: [["SO3", ["S1", "O1", "O2", "O5"]], ["SO3", ["S2", "O3", "O4", "O6"]]],
      note: "황산 제조(접촉법)의 핵심 단계로 오산화 바나듐(V₂O₅) 촉매를 쓴다. 대기 중에서는 산성비의 원인이 된다." },
  };

  Object.assign(reactions, {
    hf: { name: "플루오린화 수소 생성", group: "합성", arrow: "→",
      reactants: [["H2", ["H1", "H2"]], ["F2", ["F1", "F2"]]],
      products: [["HF", ["F1", "H1"]], ["HF", ["F2", "H2"]]],
      note: "플루오린은 반응성이 가장 큰 원소로, 수소와 어두운 곳에서도 격렬하게 반응한다. 같은 할로젠인 염소보다 훨씬 큰 열이 나온다." },
    propane: { name: "프로페인 연소", group: "연소", arrow: "→",
      reactants: [["C3H8", ["C1", "C2", "C3", "H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8"]],
        ["O2", ["O1", "O2"]], ["O2", ["O3", "O4"]], ["O2", ["O5", "O6"]], ["O2", ["O7", "O8"]], ["O2", ["O9", "O10"]]],
      products: [["CO2", ["C1", "O1", "O2"]], ["CO2", ["C2", "O3", "O4"]], ["CO2", ["C3", "O5", "O6"]],
        ["H2O", ["O7", "H1", "H2"]], ["H2O", ["O8", "H3", "H5"]], ["H2O", ["O9", "H6", "H4"]], ["H2O", ["O10", "H7", "H8"]]],
      note: "액화 석유 가스(LPG)의 주성분인 프로페인이 탄다. 탄소 3개는 이산화 탄소 3개로, 수소 8개는 물 4개로 간다." },
    ethanol: { name: "에탄올 연소", group: "연소", arrow: "→",
      reactants: [["C2H5OH", ["C1", "C2", "O1", "H1", "H2", "H3", "H4", "H5", "H6"]], ["O2", ["O2", "O3"]], ["O2", ["O4", "O5"]], ["O2", ["O6", "O7"]]],
      products: [["CO2", ["C1", "O2", "O3"]], ["CO2", ["C2", "O1", "O4"]], ["H2O", ["O5", "H2", "H3"]], ["H2O", ["O6", "H4", "H5"]], ["H2O", ["O7", "H6", "H1"]]],
      note: "알코올 램프의 연료가 타는 반응이다. 에탄올 분자 안의 산소 원자도 생성물로 간다." },
    h2s: { name: "황화 수소 연소", group: "연소", arrow: "→",
      reactants: [["H2S", ["S1", "H1", "H2"]], ["H2S", ["S2", "H3", "H4"]], ["O2", ["O1", "O2"]], ["O2", ["O3", "O4"]], ["O2", ["O5", "O6"]]],
      products: [["SO2", ["S1", "O1", "O2"]], ["SO2", ["S2", "O3", "O4"]], ["H2O", ["O5", "H1", "H2"]], ["H2O", ["O6", "H3", "H4"]]],
      note: "썩은 달걀 냄새가 나는 황화 수소가 타면 이산화 황이 생긴다. 화산 가스·온천에서 볼 수 있다." },
    electrolysis: { name: "물 분해", group: "분해", arrow: "→",
      reactants: [["H2O", ["O1", "H1", "H2"]], ["H2O", ["O2", "H3", "H4"]]],
      products: [["H2", ["H1", "H2"]], ["H2", ["H3", "H4"]], ["O2", ["O1", "O2"]]],
      note: "물 생성의 역반응으로 흡열 반응이다. 물을 전기 분해하면 수소와 산소가 2 : 1 의 부피비로 생긴다." },
    hi: { name: "아이오딘화 수소 분해", group: "분해", arrow: "⇌",
      reactants: [["HI", ["I1", "H1"]], ["HI", ["I2", "H2"]]],
      products: [["H2", ["H1", "H2"]], ["I2", ["I1", "I2"]]],
      note: "화학 평형을 배울 때 자주 쓰는 기체 반응이다. 반응 전후 기체 분자 수가 같아 압력을 바꿔도 평형이 이동하지 않는다." },
    chloroethane: { name: "에텐 + 염화 수소 첨가", group: "유기 반응", arrow: "→",
      reactants: [["C2H4", ["C1", "C2", "H1", "H2", "H3", "H4"]], ["HCl", ["Cl1", "H5"]]],
      products: [["C2H5Cl", ["C1", "C2", "H1", "H2", "H5", "Cl1", "H3", "H4"]]],
      note: "첨가 반응: 이중 결합이 끊어지면서 한 탄소에는 H, 다른 탄소에는 Cl 이 붙는다." },
    chlorination: { name: "메테인 염소화", group: "유기 반응", arrow: "→",
      reactants: [["CH4", ["C1", "H1", "H2", "H3", "H4"]], ["Cl2", ["Cl1", "Cl2"]]],
      products: [["CH3Cl", ["C1", "Cl1", "H1", "H2", "H3"]], ["HCl", ["Cl2", "H4"]]],
      note: "치환 반응: 빛을 쪼이면 메테인의 수소 원자 하나가 염소 원자로 바뀐다. 첨가 반응과 달리 분자 수가 그대로다." },
    hydration: { name: "에텐 수화 (에탄올 합성)", group: "유기 반응", arrow: "→",
      reactants: [["C2H4", ["C1", "C2", "H1", "H2", "H3", "H4"]], ["H2O", ["O1", "H5", "H6"]]],
      products: [["C2H5OH", ["C1", "C2", "O1", "H6", "H1", "H2", "H5", "H3", "H4"]]],
      note: "산 촉매에서 물이 이중 결합에 첨가되어 에탄올이 된다. 공업적으로 에탄올을 만드는 방법이다." },
    reforming: { name: "수증기 개질", group: "공업", arrow: "⇌",
      reactants: [["CH4", ["C1", "H1", "H2", "H3", "H4"]], ["H2O", ["O1", "H5", "H6"]]],
      products: [["CO", ["C1", "O1"]], ["H2", ["H1", "H2"]], ["H2", ["H3", "H4"]], ["H2", ["H5", "H6"]]],
      note: "천연가스로 수소를 만드는 주된 방법으로, 니켈 촉매와 높은 온도가 필요한 흡열 반응이다." },
    shift: { name: "수성 가스 전환", group: "공업", arrow: "⇌",
      reactants: [["CO", ["C1", "O1"]], ["H2O", ["O2", "H1", "H2"]]],
      products: [["CO2", ["C1", "O1", "O2"]], ["H2", ["H1", "H2"]]],
      note: "수증기 개질로 생긴 일산화 탄소를 수증기와 반응시켜 수소를 더 얻는다." },
    methanol: { name: "메탄올 합성", group: "공업", arrow: "⇌",
      reactants: [["CO", ["C1", "O1"]], ["H2", ["H1", "H2"]], ["H2", ["H3", "H4"]]],
      products: [["CH3OH", ["C1", "O1", "H1", "H2", "H3", "H4"]]],
      note: "구리·아연 산화물 촉매에서 일산화 탄소와 수소로 메탄올을 만든다. 기체 분자 3개가 1개로 줄어 높은 압력이 유리하다." },
    ostwald: { name: "암모니아 산화 (오스트발트법)", group: "공업", arrow: "→",
      reactants: [["NH3", ["N1", "H1", "H2", "H3"]], ["NH3", ["N2", "H4", "H5", "H6"]], ["NH3", ["N3", "H7", "H8", "H9"]], ["NH3", ["N4", "H10", "H11", "H12"]],
        ["O2", ["O1", "O2"]], ["O2", ["O3", "O4"]], ["O2", ["O5", "O6"]], ["O2", ["O7", "O8"]], ["O2", ["O9", "O10"]]],
      products: [["NO", ["N1", "O1"]], ["NO", ["N2", "O2"]], ["NO", ["N3", "O3"]], ["NO", ["N4", "O4"]],
        ["H2O", ["O5", "H1", "H2"]], ["H2O", ["O6", "H3", "H4"]], ["H2O", ["O7", "H5", "H6"]], ["H2O", ["O8", "H7", "H8"]], ["H2O", ["O9", "H9", "H10"]], ["H2O", ["O10", "H11", "H12"]]],
      note: "질산 제조의 첫 단계로 백금 촉매에서 일어난다. 여기서 생긴 NO 가 NO₂ 를 거쳐 질산이 된다." },
    lightning: { name: "일산화 질소 생성", group: "대기", arrow: "→",
      reactants: [["N2", ["N1", "N2"]], ["O2", ["O1", "O2"]]],
      products: [["NO", ["N1", "O1"]], ["NO", ["N2", "O2"]]],
      note: "흡열 반응이라 번개나 자동차 엔진 속처럼 온도가 매우 높을 때 일어난다. 공기 중 질소가 질소 산화물이 되는 시작점이다." },
  });
  // ── 생명과 생활 속 반응: '우리 주변의 분자'(PubChem 구조)를 쓰는 반응
  //    auto: 원자 대응을 자동으로 (원자가 가장 적게 움직이는 대응), hf: 상태별 표준 생성 엔탈피(kJ/mol), state: 엔탈피 계산의 상태
  //    출처: H₂O(l) −285.83 · 아세트산(l) −484.1 · 아세트산 에틸(l) −479.86 · 에탄올(l) −276 · 요소(s) −333.3 · 글라이신(s) −528.52 ·
  //          글리실글라이신(s) −747.7 · L-젖산(s) −694.08 (NIST Chemistry WebBook), 포도당(s) −1271 (CRC, Wikipedia 'Glucose'),
  //          폼알데하이드(g) −108.7 (CCCBDB, Gurvich), 나머지 기체는 위 species 의 CCCBDB 값
  Object.assign(reactions, {
    respiration: { name: "세포 호흡 (포도당 산화)", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["m_glucose"], ["O2"], ["O2"], ["O2"], ["O2"], ["O2"], ["O2"]],
      products: [["CO2"], ["CO2"], ["CO2"], ["CO2"], ["CO2"], ["CO2"], ["H2O"], ["H2O"], ["H2O"], ["H2O"], ["H2O"], ["H2O"]],
      hf: { m_glucose: -1271, H2O: -285.83 }, state: "포도당 고체, 물 액체, 나머지 기체",
      note: "세포의 미토콘드리아에서 포도당이 여러 단계를 거쳐 산소와 반응해 이산화 탄소와 물이 되고, 나오는 에너지로 ATP 를 만든다. 전체로 보면 포도당이 타는 반응과 같다." },
    photosynthesis: { name: "광합성", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["CO2"], ["CO2"], ["CO2"], ["CO2"], ["CO2"], ["CO2"], ["H2O"], ["H2O"], ["H2O"], ["H2O"], ["H2O"], ["H2O"]],
      products: [["m_glucose"], ["O2"], ["O2"], ["O2"], ["O2"], ["O2"], ["O2"]],
      hf: { m_glucose: -1271, H2O: -285.83 }, state: "포도당 고체, 물 액체, 나머지 기체",
      note: "식물의 엽록체가 빛 에너지로 이산화 탄소와 물에서 포도당과 산소를 만든다. 세포 호흡의 역반응으로 흡열 반응이다. 실제로 나오는 산소는 물 분자의 산소에서 온다." },
    fermentation: { name: "알코올 발효", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["m_glucose"]],
      products: [["C2H5OH"], ["C2H5OH"], ["CO2"], ["CO2"]],
      hf: { m_glucose: -1271, C2H5OH: -276 }, state: "포도당 고체, 에탄올 액체, 이산화 탄소 기체",
      note: "효모가 산소 없이 포도당을 분해해 에탄올과 이산화 탄소를 만든다. 술을 빚고 빵 반죽이 부푸는 원리이다." },
    lactic: { name: "젖산 발효", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["m_glucose"]],
      products: [["m_lactic_acid"], ["m_lactic_acid"]],
      hf: { m_glucose: -1271, m_lactic_acid: -694.08 }, state: "모두 고체",
      note: "젖산균이 요구르트·김치를 만들 때, 그리고 산소가 모자란 근육에서 일어난다. 포도당 하나가 젖산 둘로 나뉜다." },
    vinegar: { name: "에탄올 산화 (술 → 식초)", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["C2H5OH"], ["O2"]],
      products: [["m_acetic_acid"], ["H2O"]],
      hf: { C2H5OH: -276, m_acetic_acid: -484.1, H2O: -285.83 }, state: "에탄올 · 아세트산 · 물 액체, 산소 기체",
      note: "초산균이 술의 에탄올을 산소로 산화시켜 식초의 아세트산을 만든다." },
    ester: { name: "에스터화 (아세트산 에틸 합성)", group: "생명과 생활", arrow: "⇌",
      reactants: [["m_acetic_acid", ["O1", "O2", "C1", "C2", "H1", "H2", "H3", "H4"]], ["C2H5OH", ["C3", "C4", "O3", "H5", "H6", "H7", "H8", "H9", "H10"]]],
      products: [["m_ethyl_acetate", ["O3", "O2", "C4", "C3", "C2", "C1", "H9", "H10", "H6", "H7", "H8", "H1", "H2", "H3"]], ["H2O", ["O1", "H4", "H5"]]],
      hf: { m_acetic_acid: -484.1, C2H5OH: -276, m_ethyl_acetate: -479.86, H2O: -285.83 }, state: "모두 액체",
      note: "산 촉매에서 카복실산과 알코올이 물을 내놓고 에스터가 된다. 과일 향의 정체이다. 산소 동위 원소(¹⁸O) 실험으로, 떨어져 나가는 물의 산소가 아세트산의 –OH 에서 온다는 것이 밝혀졌다. 이 모형도 그 대응을 따른다." },
    urea_syn: { name: "요소 합성", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["NH3"], ["NH3"], ["CO2"]],
      products: [["m_urea"], ["H2O"]],
      hf: { m_urea: -333.3, H2O: -285.83 }, state: "요소 고체, 물 액체, 나머지 기체",
      note: "암모니아와 이산화 탄소로 질소 비료인 요소를 만드는 공업 반응이다. 우리 간도 요소 회로로 암모니아를 요소로 바꾼다." },
    peptide: { name: "펩타이드 결합 (글라이신 2개)", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["m_glycine"], ["m_glycine"]],
      products: [["m_glycylglycine"], ["H2O"]],
      hf: { m_glycine: -528.52, m_glycylglycine: -747.7, H2O: -285.83 }, state: "아미노산 · 다이펩타이드 고체, 물 액체",
      note: "아미노산 두 개가 물 한 분자를 내놓고 펩타이드 결합(–CO–NH–)으로 이어진다. 단백질은 이렇게 수십~수천 개의 아미노산이 이어진 것이다. 흡열 반응이라 몸속에서는 ATP 의 에너지를 써서 리보솜이 만든다." },
    methanol_burn: { name: "메탄올 연소", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["CH3OH"], ["CH3OH"], ["O2"], ["O2"], ["O2"]],
      products: [["CO2"], ["CO2"], ["H2O"], ["H2O"], ["H2O"], ["H2O"]],
      note: "메탄올은 그을음 없이 타는 연료로 경주용 자동차·연료 전지에 쓴다." },
    formaldehyde: { name: "메탄올 산화 (폼알데하이드)", group: "생명과 생활", arrow: "→", auto: true,
      reactants: [["CH3OH"], ["CH3OH"], ["O2"]],
      products: [["m_formaldehyde"], ["m_formaldehyde"], ["H2O"], ["H2O"]],
      hf: { m_formaldehyde: -108.7 },
      note: "은 촉매에서 메탄올을 산화시켜 폼알데하이드를 만든다. 수지·접착제의 원료이다. 메탄올을 마시면 몸속에서도 이렇게 바뀌어 독성을 낸다." },
  });

  // 고르는 화면의 갈래와 순서
  const ORDER = { "합성": ["water", "ammonia", "hcl", "hf"], "연소": ["methane", "propane", "acetylene", "ethanol", "co", "h2s"],
    "분해": ["electrolysis", "peroxide", "ozone", "hi"], "유기 반응": ["hydrogenation", "chloroethane", "chlorination", "hydration"],
    "공업": ["reforming", "shift", "methanol", "ostwald", "so2"], "대기": ["lightning", "no", "dimer"],
    "생명과 생활": ["respiration", "photosynthesis", "fermentation", "lactic", "vinegar", "ester", "urea_syn", "peptide", "methanol_burn", "formaldehyde"] };

  // ── 배치 1: 분자를 주축 방향으로 돌린다 (가장 길게 퍼진 축 → x, 둘째 → y). 평면 분자는 화면을 마주 본다
  function principalTurn(key) {
    const s = species[key], c = V.mean(s.xyz), P = s.xyz.map(p => V.sub(p, c));
    const M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const p of P) for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[i][j] += p[i] * p[j];
    const { values, vectors } = jacobi(M);
    const order = [0, 1, 2].sort((a, b) => values[b] - values[a]);
    let e1 = vectors[order[0]], e2 = vectors[order[1]];
    if (values[order[1]] < 1e-6) {                                   // 직선 분자: 둘째 축은 아무거나
      e2 = Math.abs(e1[0]) < 0.9 ? V.norm(V.cross(e1, [1, 0, 0])) : V.norm(V.cross(e1, [0, 1, 0]));
    }
    const e3 = V.cross(e1, e2);
    // 기존 좌표계 (e1,e2,e3) → (x,y,z) 로 보내는 회전 = 행렬 R 의 행이 e1,e2,e3
    return P.map(p => [V.dot(p, e1), V.dot(p, e2), V.dot(p, e3)]);
  }

  function layoutReactants(list) {
    const tilts = [[12, 18], [-10, -22], [16, -14], [-14, 20]];
    const mols = list.map(([key], k) => {
      const [tx, ty] = tilts[k % tilts.length];
      const q = qmul(qaxis([0, 1, 0], ty), qaxis([1, 0, 0], tx));
      const pts = principalTurn(key).map(p => qrot(q, p));
      let r = 0; pts.forEach((p, i) => { r = Math.max(r, Math.hypot(p[0], p[1]) + elements[species[key].elements[i]].radius); });
      return { pts, r };
    });
    // 한 줄이 너무 길면 두 줄로
    const gap = 0.75, total = mols.reduce((s, m) => s + 2 * m.r + gap, -gap);
    const rows = total > 8.5 ? [mols.slice(0, Math.ceil(mols.length / 2)), mols.slice(Math.ceil(mols.length / 2))] : [mols];
    const rowH = rows.length > 1 ? Math.max(...mols.map(m => m.r)) * 2 + 0.6 : 0;
    rows.forEach((row, ri) => {
      const w = row.reduce((s, m) => s + 2 * m.r + gap, -gap);
      let x = -w / 2;
      row.forEach((m, k) => {
        x += m.r;
        // 한 줄일 때도 위아래로 조금씩 엇갈리게 놓아 단조롭지 않게
        m.center = [x, rows.length > 1 ? (0.5 - ri) * rowH : (k % 2 ? -0.32 : 0.32), (k % 2 ? 0.35 : -0.35)];
        x += m.r + gap;
      });
    });
    return mols.map(m => m.pts.map(p => V.add(p, m.center)));
  }

  // ── 배치 2: 생성물 — 최소 이동 회전(호른) 후 분자끼리 떼어 놓기
  function layoutProducts(list, startPos) {
    const mols = list.map(([key, ids]) => {
      const s = species[key], c0 = V.mean(s.xyz), A = s.xyz.map(p => V.sub(p, c0));
      const target = ids.map(id => startPos.get(id)), c1 = V.mean(target), B = target.map(p => V.sub(p, c1));
      const q = bestRotation(A, B);
      return { local: A.map(p => qrot(q, p)), center: c1, radii: s.elements.map(e => elements[e].radius) };
    });
    // 겹침 풀기: 다른 분자의 원자끼리 (반지름 합 + 1.0 Å) 보다 가까우면 분자째 밀어낸다. 앞뒤(z)로는 덜 퍼지게
    for (let it = 0; it < 400; it++) {
      let moved = false;
      for (let a = 0; a < mols.length; a++) for (let b = a + 1; b < mols.length; b++) {
        let push = [0, 0, 0];
        mols[a].local.forEach((pa, i) => mols[b].local.forEach((pb, j) => {
          const d = V.sub(V.add(pa, mols[a].center), V.add(pb, mols[b].center)), L = V.len(d) || 1e-6;
          const need = mols[a].radii[i] + mols[b].radii[j] + 1.0;
          if (L < need) push = V.add(push, V.scale(L > 1e-4 ? V.scale(d, 1 / L) : [1, 0, 0], need - L));
        }));
        if (V.len(push) > 1e-6) {
          push[2] *= 0.4;
          const s = V.scale(push, 0.25);
          mols[a].center = V.add(mols[a].center, s); mols[b].center = V.sub(mols[b].center, s); moved = true;
        }
      }
      // 너무 멀리 흩어지지 않게 가운데 쪽으로 살짝
      for (const m of mols) m.center = V.scale(m.center, 0.998);
      if (!moved && it > 20) break;
    }
    return mols.map(m => m.local.map(p => V.add(p, m.center)));
  }

  // ── 우회 변위: 경로 중간(sin πt 로 커졌다 작아짐)에 서로 비켜 가도록
  function detours(ids, start, end, radius) {
    const n = ids.length, off = ids.map(() => [0, 0, 0]);
    const S = ids.map(id => start.get(id)), E = ids.map(id => end.get(id));
    for (let it = 0; it < 60; it++) {
      for (let s = 1; s <= 9; s++) {
        const t = s / 10, w = Math.sin(Math.PI * t);
        const P = S.map((p, i) => V.add(V.lerp(p, E[i], t), V.scale(off[i], w)));
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
          const d = V.sub(P[i], P[j]), L = V.len(d), need = (radius[i] + radius[j]) * 1.15 + 0.12;
          if (L >= need) continue;
          let dir = L > 1e-4 ? V.scale(d, 1 / L) : null;
          if (!dir) { const m = V.norm(V.sub(E[i], S[i])); dir = V.norm(V.cross(m, [0, 0, 1])); }
          const k = (need - L) * 0.25 / w;
          off[i] = V.add(off[i], V.scale(dir, k)); off[j] = V.sub(off[j], V.scale(dir, k));
        }
      }
    }
    return new Map(ids.map((id, i) => { const o = off[i], l = V.len(o); return [id, l > 1.4 ? V.scale(o, 1.4 / l) : o]; }));
  }

  const add1 = (map, key, n = 1) => map.set(key, (map.get(key) || 0) + n);
  const orderMark = o => (o === 1 ? "–" : o === 2 ? "=" : o === 3 ? "≡" : "⋯");
  const orderText = o => (o === 1.5 ? "1½" : Math.abs(o - 4 / 3) < 1e-6 ? "1⅓" : String(o));
  function bondLabel(a, b, order) {
    const ordered = elements[a].number >= elements[b].number ? [a, b] : [b, a];
    return ordered.join(orderMark(order)) + (Number.isInteger(order) ? "" : " (차수 " + orderText(order) + ")");
  }

  function buildSide(list, positions) {
    const atoms = new Map(), groups = [], bonds = [];
    const moleculeCounts = new Map(), atomCounts = new Map(), bondCounts = new Map();
    list.forEach(([key, ids], m) => {
      const s = species[key];
      if (!s) throw new Error("없는 분자: " + key);
      if (ids.length !== s.elements.length) throw new Error(key + ": 분자와 원자 번호의 개수가 다릅니다.");
      add1(moleculeCounts, key);
      const group = { speciesKey: key, ids, index: moleculeCounts.get(key) };
      s.elements.forEach((el, i) => {
        const id = ids[i];
        if (atoms.has(id)) throw new Error("한쪽에 같은 원자 번호가 두 번: " + id);
        if (id.replace(/\d+$/, "") !== el) throw new Error(id + " 은(는) " + el + " 자리에 올 수 없습니다.");
        atoms.set(id, { id, element: el, position: positions[m][i], group, neighbors: [] });
        add1(atomCounts, el);
      });
      for (const [i, j, order] of s.bonds) {
        const a = atoms.get(ids[i]), b = atoms.get(ids[j]);
        a.neighbors.push({ id: b.id, order }); b.neighbors.push({ id: a.id, order });
        bonds.push({ a: a.id, b: b.id, order });
        add1(bondCounts, bondLabel(a.element, b.element, order));
      }
      groups.push(group);
    });
    return { atoms, groups, bonds, moleculeCounts, atomCounts, bondCounts };
  }

  const angleAt = (p, o, q) => {
    const u = V.norm(V.sub(p, o)), v = V.norm(V.sub(q, o));
    return Math.acos(Math.max(-1, Math.min(1, V.dot(u, v)))) * 180 / Math.PI;
  };
  const dihedralAt = (a, b, c, d) => {
    const b1 = V.sub(b, a), b2 = V.sub(c, b), b3 = V.sub(d, c);
    const n1 = V.cross(b1, b2), n2 = V.cross(b2, b3), m = V.cross(n1, V.norm(b2));
    return Math.abs(Math.atan2(V.dot(m, n2), V.dot(n1, n2)) * 180 / Math.PI);
  };
  // 분자 모양 설명 (각은 3차원 좌표에서 계산)
  function shapeOf(key) {
    const s = species[key], out = { key, name: s.name, formula: s.formula, shape: s.shape };
    if (s.angle) {
      const [i, j, k] = s.angle;
      out.angleAtoms = s.angle; out.angle = angleAt(s.xyz[i], s.xyz[j], s.xyz[k]);
      out.angleName = s.elements[i] + "–" + s.elements[j] + "–" + s.elements[k];
    }
    if (s.dihedral) { const [a, b, c, d] = s.dihedral; out.dihedral = dihedralAt(s.xyz[a], s.xyz[b], s.xyz[c], s.xyz[d]); }
    return out;
  }

  function buildReaction(key) {
    const def0 = reactions[key], prep = prepare(def0, key);
    const def = { ...def0, reactants: prep.reactants, products: prep.products };
    const startPos = layoutReactants(def.reactants);
    const before = buildSide(def.reactants, startPos);
    const posMap = new Map([...before.atoms].map(([id, a]) => [id, a.position]));
    const after = buildSide(def.products, layoutProducts(def.products, posMap));
    if (before.atoms.size !== after.atoms.size) throw new Error("반응 전후 원자 수가 다릅니다.");
    for (const [id, atom] of before.atoms) {
      if (after.atoms.get(id)?.element !== atom.element) throw new Error("반응 전후 원자가 맞지 않습니다: " + id);
    }
    // 반응물 쪽 무게중심을 원점으로 (화면 가운데)
    const center = V.mean([...before.atoms.values(), ...after.atoms.values()].map(a => a.position));
    for (const side of [before, after]) for (const a of side.atoms.values()) a.position = V.sub(a.position, center);
    const ids = [...before.atoms.keys()];
    const radius = ids.map(id => elements[before.atoms.get(id).element].radius);
    const offsets = detours(ids, new Map(ids.map(id => [id, before.atoms.get(id).position])),
      new Map(ids.map(id => [id, after.atoms.get(id).position])), radius);
    // 반응 엔탈피 ΔH° = Σ ΔfH°(생성물) − Σ ΔfH°(반응물)
    const hf = k => def.hf?.[k] ?? species[k].Hf;
    const sumHf = list => list.reduce((s, [k]) => s + hf(k), 0);
    const Hr = sumHf(def.reactants), Hp = sumHf(def.products);
    const kinds = side => [...new Set(side.map(([k]) => k))];
    return {
      key, name: def.name, arrow: def.arrow, note: def.note, before, after, offsets,
      enthalpy: { reactants: Hr, products: Hp, dH: Hp - Hr, state: def.state || "모두 기체" },
      shapes: { before: kinds(def.reactants).map(shapeOf), after: kinds(def.products).map(shapeOf) },
    };
  }

  // ── 분자 구조 보기: 분자 하나를 반응 화면과 같은 형식(반응 전 = 반응 후)으로 만든다
  const MASS = { H: 1.008, C: 12.011, N: 14.007, O: 15.999, F: 18.998, S: 32.06, Cl: 35.45, I: 126.904 };
  const SUB = n => String(n).replace(/\d/g, d => "₀₁₂₃₄₅₆₇₈₉"[d]);
  function hillFormula(els) {
    const c = {}; for (const e of els) c[e] = (c[e] || 0) + 1;
    const keys = Object.keys(c).sort((a, b) => (c.C ? (a === "C" ? -1 : b === "C" ? 1 : a === "H" ? -1 : b === "H" ? 1 : 0) : 0) || a.localeCompare(b));
    return keys.map(k => k + (c[k] > 1 ? SUB(c[k]) : "")).join("");
  }
  const molData = () => (typeof MOLECULES !== "undefined" ? MOLECULES : globalThis.MOLECULES);
  // '우리 주변의 분자' 하나를 species 에 등록하고 species 키를 돌려준다
  function registerMolecule(key) {
    const M = molData()?.items[key];
    if (!M) return key;
    if (M.species) return M.species;
    species[key] ??= { name: M.name.replace(/ \(.*\)$/, ""), formula: hillFormula(M.elements), elements: M.elements, xyz: M.xyz, bonds: M.bonds, shape: "", Hf: null, cid: M.cid };
    return key;
  }
  // 헝가리안 방법: n×n 비용 행렬의 최소 비용 짝짓기 → 각 행의 열 번호
  function hungarian(C) {
    const n = C.length, INF = 1e18, u = new Array(n + 1).fill(0), v = new Array(n + 1).fill(0), p = new Array(n + 1).fill(0), way = new Array(n + 1).fill(0);
    for (let i = 1; i <= n; i++) {
      p[0] = i; let j0 = 0; const minv = new Array(n + 1).fill(INF), used = new Array(n + 1).fill(false);
      do {
        used[j0] = true; const i0 = p[j0]; let delta = INF, j1 = 0;
        for (let j = 1; j <= n; j++) if (!used[j]) {
          const cur = C[i0 - 1][j - 1] - u[i0] - v[j];
          if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
          if (minv[j] < delta) { delta = minv[j]; j1 = j; }
        }
        for (let j = 0; j <= n; j++) if (used[j]) { u[p[j]] += delta; v[j] -= delta; } else minv[j] -= delta;
        j0 = j1;
      } while (p[j0] !== 0);
      do { const j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0);
    }
    const ans = new Array(n);
    for (let j = 1; j <= n; j++) ans[p[j] - 1] = j - 1;
    return ans;
  }
  // 원자 대응 자동: 반응물 원자에 번호를 붙이고, 생성물 자리마다 '가장 적게 움직이는' 원자를 원소별로 짝짓는다.
  // 짝짓기 → 생성물 배치(호른) → 다시 짝짓기를 몇 번 되풀이한다
  const autoCache = {};
  let Chemistry_rebuild = false;
  // 자동 원자 대응을 미리 계산해 둔 것 (원자가 적게 움직이고 결합을 많이 지키는 대응). 반응을 바꾸면 Chemistry._rebuildMaps() 로 다시 만든다
  const AUTO_MAPS = {"respiration":{"reactants":[["m_glucose",["O1","O2","O3","O4","O5","O6","C1","C2","C3","C4","C5","C6","H1","H2","H3","H4","H5","H6","H7","H8","H9","H10","H11","H12"]],["O2",["O7","O8"]],["O2",["O9","O10"]],["O2",["O11","O12"]],["O2",["O13","O14"]],["O2",["O15","O16"]],["O2",["O17","O18"]]],"products":[["CO2",["C3","O9","O17"]],["CO2",["C6","O13","O14"]],["CO2",["C5","O5","O1"]],["CO2",["C4","O12","O10"]],["CO2",["C1","O16","O15"]],["CO2",["C2","O18","O11"]],["H2O",["O7","H5","H2"]],["H2O",["O6","H7","H12"]],["H2O",["O2","H6","H8"]],["H2O",["O4","H10","H3"]],["H2O",["O3","H9","H1"]],["H2O",["O8","H4","H11"]]]},"photosynthesis":{"reactants":[["CO2",["C1","O1","O2"]],["CO2",["C2","O3","O4"]],["CO2",["C3","O5","O6"]],["CO2",["C4","O7","O8"]],["CO2",["C5","O9","O10"]],["CO2",["C6","O11","O12"]],["H2O",["O13","H1","H2"]],["H2O",["O14","H3","H4"]],["H2O",["O15","H5","H6"]],["H2O",["O16","H7","H8"]],["H2O",["O17","H9","H10"]],["H2O",["O18","H11","H12"]]],"products":[["m_glucose",["O3","O15","O17","O12","O8","O1","C3","C5","C2","C6","C4","C1","H6","H10","H3","H12","H8","H4","H2","H5","H9","H11","H7","H1"]],["O2",["O9","O11"]],["O2",["O2","O4"]],["O2",["O6","O5"]],["O2",["O7","O10"]],["O2",["O13","O14"]],["O2",["O16","O18"]]]},"fermentation":{"reactants":[["m_glucose",["O1","O2","O3","O4","O5","O6","C1","C2","C3","C4","C5","C6","H1","H2","H3","H4","H5","H6","H7","H8","H9","H10","H11","H12"]]],"products":[["C2H5OH",["C3","C6","O6","H12","H3","H8","H5","H7","H6"]],["C2H5OH",["C2","C4","O4","H1","H10","H9","H2","H4","H11"]],["CO2",["C1","O2","O3"]],["CO2",["C5","O5","O1"]]]},"lactic":{"reactants":[["m_glucose",["O1","O2","O3","O4","O5","O6","C1","C2","C3","C4","C5","C6","H1","H2","H3","H4","H5","H6","H7","H8","H9","H10","H11","H12"]]],"products":[["m_lactic_acid",["O6","O1","O5","C6","C3","C5","H6","H3","H7","H5","H12","H10"]],["m_lactic_acid",["O3","O2","O4","C2","C4","C1","H2","H11","H4","H1","H9","H8"]]]},"vinegar":{"reactants":[["C2H5OH",["C1","C2","O1","H1","H2","H3","H4","H5","H6"]],["O2",["O2","O3"]]],"products":[["m_acetic_acid",["O1","O2","C1","C2","H3","H4","H2","H1"]],["H2O",["O3","H5","H6"]]]},"urea_syn":{"reactants":[["NH3",["N1","H1","H2","H3"]],["NH3",["N2","H4","H5","H6"]],["CO2",["C1","O1","O2"]]],"products":[["m_urea",["O1","N2","N1","C1","H5","H6","H3","H2"]],["H2O",["O2","H1","H4"]]]},"peptide":{"reactants":[["m_glycine",["O1","O2","N1","C1","C2","H1","H2","H3","H4","H5"]],["m_glycine",["O3","O4","N2","C3","C4","H6","H7","H8","H9","H10"]]],"products":[["m_glycylglycine",["O4","O1","O2","N1","N2","C1","C4","C3","C2","H1","H2","H4","H7","H6","H8","H9","H5"]],["H2O",["O3","H3","H10"]]]},"methanol_burn":{"reactants":[["CH3OH",["C1","O1","H1","H2","H3","H4"]],["CH3OH",["C2","O2","H5","H6","H7","H8"]],["O2",["O3","O4"]],["O2",["O5","O6"]],["O2",["O7","O8"]]],"products":[["CO2",["C1","O7","O5"]],["CO2",["C2","O8","O2"]],["H2O",["O4","H5","H6"]],["H2O",["O1","H2","H4"]],["H2O",["O6","H3","H1"]],["H2O",["O3","H8","H7"]]]},"formaldehyde":{"reactants":[["CH3OH",["C1","O1","H1","H2","H3","H4"]],["CH3OH",["C2","O2","H5","H6","H7","H8"]],["O2",["O3","O4"]]],"products":[["m_formaldehyde",["O3","C1","H1","H2"]],["m_formaldehyde",["O2","C2","H6","H7"]],["H2O",["O1","H4","H3"]],["H2O",["O4","H5","H8"]]]}};
  function prepare(def, key) {
    const reg = list => list.map(([k, ids]) => [registerMolecule(k), ids]);
    let reactants = reg(def.reactants), products = reg(def.products);
    if (!def.auto) return { reactants, products };
    if (autoCache[key]) return autoCache[key];
    if (AUTO_MAPS[key] && !Chemistry_rebuild) return (autoCache[key] = AUTO_MAPS[key]);   // 미리 계산해 둔 대응 (아래 AUTO_MAPS)
    const cnt = {};
    reactants = reactants.map(([k]) => [k, species[k].elements.map(e => e + (cnt[e] = (cnt[e] || 0) + 1))]);
    const rPos = layoutReactants(reactants), start = new Map();
    reactants.forEach(([, ids], m) => ids.forEach((id, i) => start.set(id, rPos[m][i])));
    const slots = [];                                   // 생성물의 원자 자리 [분자, 원자, 원소]
    products.forEach(([k], m) => species[k].elements.forEach((e, i) => slots.push([m, i, e])));
    // 반응물의 결합(원자 쌍) — 가능한 한 끊지 않는 대응을 고른다
    const rBond = new Set();
    reactants.forEach(([k, rid]) => species[k].bonds.forEach(([i, j]) => { rBond.add(rid[i] + "|" + rid[j]); rBond.add(rid[j] + "|" + rid[i]); }));
    const pNb = products.map(([k]) => { const nb = species[k].elements.map(() => []); species[k].bonds.forEach(([i, j]) => { nb[i].push(j); nb[j].push(i); }); return nb; });
    const elements = [...new Set(slots.map(s => s[2]))];
    let seed = 7; const rand = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const kept = ids => products.reduce((t, [k], m) => t + species[k].bonds.filter(([i, j]) => rBond.has(ids[m][i] + "|" + ids[m][j])).length, 0);
    let best = null;
    for (let trial = 0; trial < 10; trial++) {
      // 처음 배치: 생성물을 늘어놓되 시도마다 순서와 방향을 바꾼다
      const order = products.map((_, m) => m); if (trial) order.sort(() => rand() - 0.5);
      let pPos = new Array(products.length);
      const lay = layoutReactants(order.map(m => products[m]));
      order.forEach((m, o) => {
        const c = V.mean(lay[o]), q = trial ? qaxis([rand() - 0.5, rand() - 0.5, rand() - 0.5], 360 * rand()) : [1, 0, 0, 0];
        pPos[m] = lay[o].map(p => V.add(c, qrot(q, V.sub(p, c))));
      });
      let ids = products.map(([k]) => species[k].elements.map(() => null));
      for (let it = 0; it < 8; it++) {
        const w = it < 2 ? 0 : 3.0;                     // 처음엔 거리만, 그다음엔 결합을 지키는 쪽에 점수
        for (const el of elements) {
          const mine = slots.filter(s => s[2] === el), atoms = [...start.keys()].filter(id => id.replace(/\d+$/, "") === el);
          if (mine.length !== atoms.length) throw new Error(key + ": " + el + " 원자 수가 반응 전후에 다릅니다.");
          const C = mine.map(([m, i]) => atoms.map(id => {
            const d = V.sub(pPos[m][i], start.get(id));
            let bonus = 0; for (const j of pNb[m][i]) if (ids[m][j] && rBond.has(id + "|" + ids[m][j])) bonus++;
            return V.dot(d, d) - w * bonus;
          }));
          hungarian(C).forEach((j, r) => { const [m, i] = mine[r]; ids[m][i] = atoms[j]; });
        }
        pPos = layoutProducts(products.map(([k], m) => [k, ids[m].slice()]), start);
      }
      // 국소 탐색: 같은 원소 두 자리의 원자를 맞바꿔 결합을 더 지키면(거리는 조금 손해 봐도) 바꾼다
      for (let pass = 0; pass < 3; pass++) {
        let improved = true, guard = 0;
        const sc = () => { let tr = 0; products.forEach((_, m) => ids[m].forEach((id, i) => { const d = V.sub(pPos[m][i], start.get(id)); tr += V.dot(d, d); })); return kept(ids) * 20 - tr; };
        let cur = sc();
        while (improved && guard++ < 40) {
          improved = false;
          for (const el of elements) {
            const mine = slots.filter(s => s[2] === el);
            for (let a = 0; a < mine.length; a++) for (let b = a + 1; b < mine.length; b++) {
              const [ma, ia] = mine[a], [mb, ib] = mine[b];
              [ids[ma][ia], ids[mb][ib]] = [ids[mb][ib], ids[ma][ia]];
              const s2 = sc();
              if (s2 > cur + 1e-9) { cur = s2; improved = true; } else [ids[ma][ia], ids[mb][ib]] = [ids[mb][ib], ids[ma][ia]];
            }
          }
        }
        pPos = layoutProducts(products.map(([k], m) => [k, ids[m].slice()]), start);
      }
      let travel = 0; products.forEach((_, m) => ids[m].forEach((id, i) => { const d = V.sub(pPos[m][i], start.get(id)); travel += V.dot(d, d); }));
      const score = kept(ids) * 20 - travel;
      if (!best || score > best.score) best = { score, ids: ids.map(a => a.slice()) };
    }
    return (autoCache[key] = { reactants, products: products.map(([k], m) => [k, best.ids[m]]) });
  }

  function buildMolecule(key) {
    const M = molData().items[key];
    const sk = registerMolecule(key);
    const s = species[sk], count = {};
    const ids = s.elements.map(e => e + (count[e] = (count[e] || 0) + 1));
    const pts = principalTurn(sk);
    const before = buildSide([[sk, ids]], [pts]), after = buildSide([[sk, ids]], [pts.map(p => p.slice())]);
    const mass = s.elements.reduce((t, e) => t + MASS[e], 0);
    return {
      key, kind: "molecule", name: M.name, desc: M.desc, formula: s.formula, hill: hillFormula(s.elements), mass,
      source: M.species ? { kind: "cccbdb", cas: s.cas } : { kind: "pubchem", cid: M.cid, iupac: M.iupac },
      speciesKey: sk, arrow: "", note: M.desc, before, after, offsets: new Map(ids.map(id => [id, [0, 0, 0]])),
      enthalpy: null, shapes: { before: [shapeOf(sk)], after: [] },
    };
  }

  function groupName(side, group) {
    const numbered = side.moleculeCounts.get(group.speciesKey) > 1;
    return species[group.speciesKey].name + " 분자" + (numbered ? " " + numberTag(group.index) : "");
  }

  return { _rebuildMaps: () => { Chemistry_rebuild = true; const out = {}; for (const [k, r] of Object.entries(reactions)) if (r.auto) out[k] = prepare(r, k); Chemistry_rebuild = false; return out; },
    elements, species, reactions, ORDER, buildReaction, buildMolecule, MASS, atomLabel, groupName, orderText, V, angleAt };
})();
if (typeof module !== "undefined") module.exports = Chemistry;

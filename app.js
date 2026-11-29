(() => {
  const byId = id => document.getElementById(id);
  // 효과음: sound.js 를 못 읽었거나(오래된 캐시 등) 소리 장치에서 오류가 나도 재생·화면은 계속 동작해야 한다
  const Sound = new Proxy({}, {
    get: (_, name) => (...args) => {
      try { const S = window.ReactionSound; if (S && typeof S[name] === "function") return S[name](...args); }
      catch (e) { console.warn("효과음 오류", e); }
    },
    set: (_, name, value) => { try { if (window.ReactionSound) window.ReactionSound[name] = value; } catch (e) { console.warn(e); } return true; },
  });
  const checked = id => byId(id)?.checked ?? true;
  const progressInput = byId("progress");
  const atomInput = byId("atom");
  const playButton = byId("play");
  let viewer = null, model = null, mode = "reaction";
  let progress = 0, playing = false, frame = 0, phase = "";

  function showMessage(message) {
    byId("unavailable").textContent = message;
    byId("unavailable").hidden = false;
    for (const id of ["play", "progress", "start", "end", "view-reset", "show-labels", "show-angles", "show-quality", "show-cine", "show-sound", "fullscreen", "see-before", "see-after"]) if (byId(id)) byId(id).disabled = true;
  }

  function textElement(tag, text, className) {
    const element = document.createElement(tag);
    element.textContent = text;
    if (className) element.className = className;
    return element;
  }

  function dot(element, className) {
    const marker = document.createElement("i");
    marker.className = className;
    marker.setAttribute("aria-hidden", "true");
    marker.style.setProperty("--element", Chemistry.elements[element].color);
    return marker;
  }

  // ── 고르기: 위쪽 드롭다운 하나 (갈래별 묶음). 모드에 따라 반응 또는 분자 목록
  const picker = byId("picker");
  const listFor = m => m === "reaction"
    ? Object.entries(Chemistry.ORDER).map(([g, keys]) => [g, keys.map(k => [k, Chemistry.reactions[k].name])])
    : Object.entries(MOLECULES.order).map(([g, keys]) => [g, keys.map(k => [k, MOLECULES.items[k].name])]);
  function drawPicker() {
    picker.replaceChildren();
    for (const [g, list] of listFor(mode)) {
      const og = document.createElement("optgroup");
      og.label = g + " (" + list.length + ")";
      for (const [k, name] of list) og.append(new Option(name, k));
      picker.append(og);
    }
    picker.setAttribute("aria-label", mode === "reaction" ? "화학 반응 고르기" : "분자 고르기");
  }
  const allKeys = () => listFor(mode).flatMap(([, list]) => list.map(([k]) => k));
  function step(d) {
    const keys = allKeys(), i = keys.indexOf(picker.value);
    open(keys[(i + d + keys.length) % keys.length]);
  }
  function open(key) { if (mode === "reaction") loadReaction(key); else loadMolecule(key); }

  // ── 모드 바꾸기: 반응 ↔ 분자 구조
  const remembered = { reaction: "water", molecule: "m_caffeine" };
  function setMode(m, key) {
    if (m !== mode) pause();
    mode = m;
    document.body.classList.toggle("mode-molecule", m === "molecule");
    document.querySelectorAll(".mode-tabs button").forEach(b => b.setAttribute("aria-selected", String(b.dataset.mode === m)));
    drawPicker();
    // 분자 보기: 원자 번호는 끄고(큰 분자는 번호가 빽빽하다) 천천히 돌린다
    const labels = byId("show-labels");
    labels.checked = m === "reaction";
    if (viewer) viewer.labelsVisible = labels.checked;
    viewer?.setAutoRotate(m === "molecule" && checked("show-rotate"));
    viewer?.setSpaceFill(m === "molecule" && byId("show-space").checked);
    if (viewer) viewer.autoFit = m === "molecule";
    byId("foot-help").textContent = m === "reaction"
      ? "드래그 회전 · 휠 확대 · 스페이스 재생 · 점선 막대는 공명 구조의 평균 결합"
      : "드래그 회전 · 휠 확대 · ‹ › 또는 ← → 로 다른 분자 · 점선 막대는 공명(방향족) 결합";
    open(key || remembered[m]);
  }

  function drawEquation() {
    const container = byId("equation");
    container.replaceChildren();
    function appendSide(counts) {
      let first = true;
      for (const [speciesKey, count] of counts) {
        if (!first) container.append(textElement("span", " + ", "operator"));
        if (count > 1) container.append(textElement("span", String(count), "coefficient"));
        container.append(document.createTextNode(Chemistry.species[speciesKey].formula));
        first = false;
      }
    }
    appendSide(model.before.moleculeCounts);
    container.append(textElement("span", " " + model.arrow + " ", "arrow"));
    appendSide(model.after.moleculeCounts);
    byId("reaction-name").textContent = model.name;
    // 긴 반응식은 글자를 줄인다
    const len = container.textContent.length;
    container.style.fontSize = len > 34 ? "clamp(19px, 2.2vw, 30px)" : len > 24 ? "clamp(23px, 2.6vw, 38px)" : "";
  }

  function drawLedger() {
    const body = byId("counts");
    const legend = byId("legend");
    body.replaceChildren();
    legend.replaceChildren();
    function heading(text) {
      const row = body.insertRow();
      row.className = "divider";
      const cell = textElement("th", text);
      cell.colSpan = 3;
      row.append(cell);
    }
    function values(label, before, after, marker) {
      const row = body.insertRow();
      const cell = document.createElement("th");
      cell.scope = "row";
      if (marker) cell.append(marker);
      cell.append(label);
      row.append(cell, textElement("td", String(before)), textElement("td", String(after)));
      if (before !== after) row.classList.add("changed");
    }
    heading("원자 수");
    const symbols = [...model.before.atomCounts.keys()].sort((a, b) => Chemistry.elements[a].number - Chemistry.elements[b].number);
    for (const symbol of symbols) {
      const name = Chemistry.elements[symbol].name;
      const legendItem = document.createElement("span");
      legendItem.append(dot(symbol, "dot"), name + " " + symbol);
      legend.append(legendItem);
      values(name + " " + symbol, model.before.atomCounts.get(symbol), model.after.atomCounts.get(symbol), dot(symbol, "atom-dot"));
    }
    body.lastElementChild.classList.add("last");
    heading("결합 수");
    const bonds = new Set([...model.before.bondCounts.keys(), ...model.after.bondCounts.keys()]);
    for (const name of bonds) values(name, model.before.bondCounts.get(name) || 0, model.after.bondCounts.get(name) || 0);
  }

  // 엔탈피 그림: 반응물·생성물 높이 차이로 발열/흡열
  function drawEnergy() {
    const { reactants, products, dH } = model.enthalpy;
    const fmt = v => (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toLocaleString("ko-KR", { maximumFractionDigits: 1, minimumFractionDigits: 1 });
    byId("dh").textContent = "ΔH° = " + fmt(dH) + " kJ";
    byId("dh-kind").textContent = dH < 0 ? "발열 반응 — 생성물의 엔탈피가 더 낮다" : "흡열 반응 — 생성물의 엔탈피가 더 높다";
    byId("dh-detail").textContent = "ΣΔfH° 반응물 " + fmt(reactants) + " · 생성물 " + fmt(products) + " (kJ, 298 K, " + model.enthalpy.state + ")";
    const svg = byId("energy-diagram"), top = Math.max(reactants, products), bot = Math.min(reactants, products);
    const y = v => top === bot ? 46 : 14 + (top - v) / (top - bot) * 62;
    const yr = y(reactants), yp = y(products), exo = dH < 0;
    svg.innerHTML = `
      <line x1="6" y1="${yr}" x2="46" y2="${yr}" class="lvl"/><text x="26" y="${yr - 4}" class="lt">반응물</text>
      <line x1="74" y1="${yp}" x2="114" y2="${yp}" class="lvl"/><text x="94" y="${yp - 4}" class="lt">생성물</text>
      <path d="M46 ${yr} C 60 ${yr}, 60 ${yp}, 74 ${yp}" class="link"/>
      <line x1="60" y1="${yr}" x2="60" y2="${yp}" class="${exo ? "exo" : "endo"}" marker-end="url(#ah)"/>
      <defs><marker id="ah" markerWidth="6" markerHeight="6" refX="3" refY="3" orient="auto"><path d="M0,0 L6,3 L0,6 z" class="${exo ? "exof" : "endof"}"/></marker></defs>`;
  }

  function drawShapes() {
    const list = byId("shapes");
    list.replaceChildren();
    const seen = new Set();
    for (const [side, label] of [["before", "반응물"], ["after", "생성물"]]) {
      for (const s of model.shapes[side]) {
        if (seen.has(s.key)) continue;
        seen.add(s.key);
        const li = document.createElement("li");
        li.append(textElement("span", label, "shape-side"));
        const body = document.createElement("div");
        body.append(textElement("strong", s.formula + " " + s.shape));
        let detail = s.name;
        if (s.angle != null) detail += " · " + s.angleName + " " + s.angle.toFixed(1) + "°";
        if (s.dihedral != null) detail += " · H–O–O–H 이면각 " + s.dihedral.toFixed(1) + "°";
        if (Chemistry.species[s.key].radical) detail += " · 홀전자 분자";
        body.append(textElement("span", detail));
        li.append(body);
        list.append(li);
      }
    }
  }

  function drawSources() {
    const box = byId("sources");
    box.replaceChildren(document.createTextNode("기체 분자 구조와 생성 엔탈피 · NIST CCCBDB"));
    const used = new Set([...model.before.moleculeCounts.keys(), ...model.after.moleculeCounts.keys()]);
    for (const [key, s] of Object.entries(Chemistry.species)) {
      if (!used.has(key)) continue;
      const a = textElement("a", s.formula);
      a.href = s.cid ? "https://pubchem.ncbi.nlm.nih.gov/compound/" + s.cid : "https://cccbdb.nist.gov/exp2x.asp?casno=" + s.cas; a.target = "_blank"; a.rel = "noopener";
      a.title = s.cid ? "PubChem 3차원 구조" : "ΔfH° " + s.Hf + " kJ/mol (" + s.ref + ")";
      box.append(a);
    }
  }

  function selectAtom(id) {
    if (!model.before.atoms.has(id)) return;
    atomInput.value = id;
    viewer?.setSelection(id);
    for (const side of ["before", "after"]) {
      const atom = model[side].atoms.get(id);
      byId(side + "-molecule").textContent = Chemistry.groupName(model[side], atom.group);
      const partners = atom.neighbors.map(n => Chemistry.atomLabel(n.id) + (Number.isInteger(n.order) ? "" : "(" + Chemistry.orderText(n.order) + ")")).join(", ");
      byId(side + "-partners").textContent = "결합 상대 " + partners;
    }
  }

  function updatePlayButton() {
    byId("play-text").textContent = playing ? "일시 정지" : progress === 1 ? "다시 재생" : "재생";
    byId("play-icon").textContent = playing ? "Ⅱ" : progress === 1 ? "↻" : "▶";
  }

  function showPhase() {
    const next = progress === 0 ? "reactants" : progress === 1 ? "products" : "mapping";
    if (next === phase) return;
    phase = next;
    const names = { reactants: "반응물", mapping: "원자 대응", products: "생성물" };
    const chip = byId("phase");
    chip.dataset.state = phase;
    chip.textContent = names[phase];
    let caption;
    if (phase === "mapping") {
      caption = "가운데 장면은 원자 번호를 따라가기 위한 그림이다. 실제 중간체와 반응 순서를 알려면 별도의 자료가 필요하다.";
    } else {
      const side = phase === "reactants" ? model.before : model.after;
      const groups = [...side.moleculeCounts].map(([s, n]) => Chemistry.species[s].name + " 분자 " + n + "개");
      const extra = phase === "products" ? "모형을 돌려 결합각을 여러 방향에서 살펴보자."
        : model.arrow === "⇌" ? "가역 반응에서 정반응 방향을 따라간다." : "원자 하나를 눌러 결합 상대를 확인해 보자.";
      caption = groups.join(", ") + ". " + extra;
    }
    byId("caption").textContent = caption;
    updatePlayButton();
  }

  function seek(value) {
    progress = Math.min(1, Math.max(0, value));
    viewer?.setProgress(progress);
    const percent = Math.round(progress * 100);
    progressInput.value = percent;
    byId("percentage").textContent = percent + "%";
    progressInput.setAttribute("aria-valuetext", "모형 재생 위치 " + percent + "%");
    showPhase();
  }

  function pause() {
    viewer?.stopCine();
    playing = false;
    cancelAnimationFrame(frame);
    updatePlayButton();
  }

  // 끊어지는 결합(차수 목록)과 새로 생기는 결합: 원자 쌍으로 비교
  function bondChanges() {
    const key = b => [b.a, b.b].sort().join("|");
    const before = new Map(model.before.bonds.map(b => [key(b), b.order])), after = new Map(model.after.bonds.map(b => [key(b), b.order]));
    return {
      broken: [...before].filter(([k, o]) => after.get(k) !== o).map(([, o]) => o),
      formed: [...after].filter(([k, o]) => before.get(k) !== o).map(([, o]) => o),
    };
  }

  function togglePlay() {
    Sound.unlock();
    if (playing) { pause(); return; }
    if (progress === 1) seek(0);
    const dH = model.enthalpy.dH;
    // 결합 흔들림: 발열이 클수록 크게 (흡열은 약하게)
    if (checked("show-cine")) try { viewer?.startCine(dH < 0 ? 0.35 + 0.65 * Math.min(1, -dH / 1500) : 0.15); } catch (e) { console.warn(e); }
    // 재생할 때 3차원 화면 전체가 보이도록 (큰 반응은 화면이 높다)
    byId("view")?.scrollIntoView?.({ block: "nearest", behavior: "smooth" });
    // 원자가 많을수록 조금 더 천천히 (카메라 연출이 있으면 조금 더 여유 있게)
    const duration = (checked("show-cine") ? 7000 : 5500) + 140 * model.before.atoms.size;
    const startTime = performance.now() - duration * progress;
    playing = true;
    updatePlayButton();
    // 효과음: 진행도가 각 지점을 지날 때 한 번씩
    const cues = [
      [0.005, () => Sound.start()],
      [0.03, () => Sound.breakBonds(bondChanges().broken)],
      [0.18, () => Sound.travel(duration * 0.64 / 1000, model.before.atoms.size)],
      [0.84, () => Sound.formBonds(bondChanges().formed.length)],
      [0.97, () => Sound.finish(dH)],
    ].filter(([at]) => at > progress);
    function tick(now) {
      seek((now - startTime) / duration);
      while (cues.length && progress >= cues[0][0]) { try { cues.shift()[1](); } catch (e) { console.warn(e); } }
      if (progress < 1) frame = requestAnimationFrame(tick);
      else pause();
    }
    frame = requestAnimationFrame(tick);
  }

  function loadReaction(key) {
    pause();
    model = Chemistry.buildReaction(key);
    viewer?.load(model);
    picker.value = key; remembered.reaction = key;
    // 원자가 많은 반응은 화면을 더 크게
    document.querySelector(".workspace").classList.toggle("big", model.before.atoms.size > 14);
    // 원자가 20개를 넘는 큰 반응(세포 호흡, 오스트발트법 등)은 번호표가 빽빽하므로 원자 번호를 기본으로 끈다
    const labels = byId("show-labels");
    labels.checked = model.before.atoms.size <= 20;
    if (viewer) viewer.labelsVisible = labels.checked;
    viewer?.resize();
    drawEquation();
    drawLedger();
    drawEnergy();
    drawShapes();
    drawSources();
    byId("note").textContent = model.note;
    atomInput.replaceChildren();
    const sorted = [...model.before.atoms.values()].sort((a, b) =>
      Chemistry.elements[a.element].number - Chemistry.elements[b.element].number || a.id.localeCompare(b.id, "en", { numeric: true }));
    for (const atom of sorted) atomInput.add(new Option(Chemistry.elements[atom.element].name + " " + Chemistry.atomLabel(atom.id), atom.id));
    selectAtom(sorted[0].id);
    phase = "";
    seek(0);
    if (history.replaceState) history.replaceState(null, "", "#" + key);
  }

  function loadMolecule(key) {
    pause();
    model = Chemistry.buildMolecule(key);
    picker.value = key; remembered.molecule = key;
    viewer?.load(model);
    viewer?.setSelection(null);
    document.querySelector(".workspace").classList.toggle("big", model.before.atoms.size > 14);
    viewer?.resize();
    viewer?.resetView();
    const group = Object.entries(MOLECULES.order).find(([, keys]) => keys.includes(key))[0];
    byId("reaction-name").textContent = group;
    const eq = byId("equation");
    eq.replaceChildren(document.createTextNode(model.name + " "), textElement("span", model.formula, "mol-formula-inline"));
    eq.style.fontSize = model.name.length > 12 ? "clamp(22px, 2.4vw, 34px)" : "";
    const chip = byId("phase"); chip.dataset.state = "molecule"; chip.textContent = model.before.atoms.size + "개 원자"; phase = "";
    // 범례 · 분자 정보
    const legend = byId("legend"); legend.replaceChildren();
    const symbols = [...model.before.atomCounts.keys()].sort((a, b) => Chemistry.elements[a].number - Chemistry.elements[b].number);
    for (const sym of symbols) { const it = document.createElement("span"); it.append(dot(sym, "dot"), Chemistry.elements[sym].name + " " + sym); legend.append(it); }
    byId("mol-formula").textContent = model.hill;
    byId("mol-mass").textContent = "몰 질량 " + model.mass.toFixed(2) + " g/mol";
    byId("mol-desc").textContent = model.desc;
    const body = byId("mol-counts"); body.replaceChildren();
    const row = (label, value, marker, cls) => {
      const tr = body.insertRow(); if (cls) tr.className = cls;
      const th = document.createElement("th"); th.scope = "row"; if (marker) th.append(marker); th.append(label);
      tr.append(th, textElement("td", String(value)));
    };
    const head = t => { const tr = body.insertRow(); tr.className = "divider"; const th = textElement("th", t); th.colSpan = 2; tr.append(th); };
    head("원자 수");
    for (const sym of symbols) row(Chemistry.elements[sym].name + " " + sym, model.before.atomCounts.get(sym), dot(sym, "atom-dot"));
    head("결합 수");
    for (const [name, n] of model.before.bondCounts) row(name, n);
    const sh = model.shapes.before[0];
    byId("mol-shape").textContent = sh?.shape ? "모양: " + sh.shape + (sh.angle != null ? " · " + sh.angleName + " " + sh.angle.toFixed(1) + "°" : "") : "";
    const src = byId("mol-source"); src.replaceChildren();
    const a = document.createElement("a"); a.target = "_blank"; a.rel = "noopener";
    if (model.source.kind === "pubchem") { a.href = "https://pubchem.ncbi.nlm.nih.gov/compound/" + model.source.cid; a.textContent = "PubChem CID " + model.source.cid; src.append("구조 자료 · ", a, " (계산된 3차원 구조)"); }
    else { a.href = "https://cccbdb.nist.gov/exp2x.asp?casno=" + model.source.cas; a.textContent = "NIST CCCBDB"; src.append("구조 자료 · ", a, " (기체 분자 실험값)"); }
    byId("note").textContent = model.desc;
    if (history.replaceState) history.replaceState(null, "", "#" + key);
  }

  if (!window.BABYLON) {
    showMessage("Babylon.js를 읽을 수 없습니다. 압축을 모두 풀고 vendor 폴더와 같은 위치에 있는 index.html을 열어 주세요.");
  } else {
    try {
      viewer = new ReactionViewer(byId("canvas"), byId("annotations"), selectAtom, () => { byId("show-quality").checked = false; });
    } catch (error) {
      console.error("3차원 화면 초기화 실패", error);
      showMessage("3차원 화면에 WebGL이 필요합니다. 브라우저의 그래픽 가속 설정을 확인해 주세요. 원자 추적과 비교표는 계속 사용할 수 있습니다.");
    }
  }

  atomInput.addEventListener("change", () => selectAtom(atomInput.value));
  byId("show-labels").addEventListener("change", event => { if (viewer) viewer.labelsVisible = event.target.checked; });
  byId("show-angles").addEventListener("change", event => { if (viewer) { viewer.anglesVisible = event.target.checked; viewer.setProgress(progress); } });
  // 전체 화면 (수업 화면용): 모형·재생 막대·설명을 함께 키운다
  const ws = document.querySelector(".workspace");
  byId("fullscreen")?.addEventListener("click", () => {
    if (document.fullscreenElement) document.exitFullscreen(); else ws.requestFullscreen?.();
  });
  document.addEventListener("fullscreenchange", () => {
    byId("fullscreen").lastChild.textContent = document.fullscreenElement ? " 화면 원래대로" : " 전체 화면";
  });
  // 스페이스: 재생·정지
  document.addEventListener("keydown", e => {
    if (e.code !== "Space" || /INPUT|SELECT|TEXTAREA|BUTTON/.test(document.activeElement?.tagName || "")) return;
    if (mode !== "reaction") return;
    e.preventDefault(); togglePlay();
  });
  byId("show-quality")?.addEventListener("change", event => viewer?.setQuality(event.target.checked));
  byId("show-sound")?.addEventListener("change", event => { Sound.enabled = event.target.checked; if (event.target.checked) Sound.click(); });
  byId("view-reset").addEventListener("click", () => viewer?.resetView());
  byId("start").addEventListener("click", () => { pause(); seek(0); });
  byId("end").addEventListener("click", () => { pause(); seek(1); });
  byId("see-before").addEventListener("click", () => { pause(); seek(0); viewer?.resetView(); });
  byId("see-after").addEventListener("click", () => { pause(); seek(1); viewer?.resetView(); });
  progressInput.addEventListener("input", () => { pause(); seek(Number(progressInput.value) / 100); });
  playButton.addEventListener("click", togglePlay);
  document.addEventListener("visibilitychange", () => { if (document.hidden) pause(); });
  picker.addEventListener("change", () => open(picker.value));
  byId("prev").addEventListener("click", () => step(-1));
  byId("next").addEventListener("click", () => step(1));
  document.querySelectorAll(".mode-tabs button").forEach(b => b.addEventListener("click", () => { if (b.dataset.mode !== mode) setMode(b.dataset.mode); }));
  byId("show-space").addEventListener("change", e => viewer?.setSpaceFill(mode === "molecule" && e.target.checked));
  byId("show-rotate").addEventListener("change", e => viewer?.setAutoRotate(mode === "molecule" && e.target.checked));
  // ← → : 이전·다음 (입력 칸에서는 제외)
  document.addEventListener("keydown", e => {
    if (!/^Arrow(Left|Right)$/.test(e.key) || /INPUT|SELECT|TEXTAREA/.test(document.activeElement?.tagName || "") || document.activeElement === byId("canvas")) return;
    e.preventDefault(); step(e.key === "ArrowLeft" ? -1 : 1);
  });
  const first = location.hash.slice(1);
  if (typeof MOLECULES !== "undefined" && MOLECULES.items[first]) setMode("molecule", first);
  else setMode("reaction", Chemistry.reactions[first] ? first : "water");
})();

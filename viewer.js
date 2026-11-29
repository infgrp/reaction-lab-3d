/* Babylon.js 로 원자, 결합, 결합각을 그린다. 화학 자료와 배치 계산은 chemistry.js 에 있다.
 *
 * 입체감을 위한 장치 (모두 내려받는 파일 없이 동작)
 *  · 물리 기반(PBR) 재질 + 투명 코팅: 분자 모형 키트처럼 매끈한 광택
 *  · 반사 환경: 화면 밖의 하늘 공과 조명판을 반사 탐침으로 한 번 찍어 환경 반사로 쓴다
 *  · 부드러운 그림자(PCF), 화면 공간 차폐(SSAO2): 원자끼리 맞닿은 곳·결합 뿌리가 어두워져 깊이가 보인다
 *  · ACES 톤 매핑, 은은한 빛 번짐, 다중 표본 안티에일리어싱
 *  · 추적하는 원자는 금빛 후광(HighlightLayer), 끊어지는 결합은 주황·생기는 결합은 청록으로 잠깐 빛난다
 *  고급 그래픽을 끄면(또는 느리면 자동으로) 그림자·SSAO·빛 번짐을 끈다
 */
class ReactionViewer {
  static HOME_ALPHA = -Math.PI / 2 - 0.055;
  static HOME_BETA = Math.PI / 2 - 0.19;
  constructor(canvas, overlay, onPick, onQualityAuto) {
    this.canvas = canvas;
    this.overlay = overlay;
    this.onQualityAuto = onQualityAuto;
    this.engine = new BABYLON.Engine(canvas, true, {
      alpha: true, premultipliedAlpha: true, stencil: true, preserveDrawingBuffer: false, powerPreference: "high-performance", antialias: true
    });
    this.engine.setHardwareScalingLevel(1 / Math.min(window.devicePixelRatio || 1, 2));
    const scene = this.scene = new BABYLON.Scene(this.engine);
    // 배경은 투명하게 두고 화면 카드의 CSS 무늬가 그대로 비치게 한다 (색 보정이 배경에 먹지 않아 경계가 안 생긴다)
    scene.clearColor = new BABYLON.Color4(0, 0, 0, 0);
    this.camera = new BABYLON.ArcRotateCamera("orbit", 0, 1.35, 6, BABYLON.Vector3.Zero(), scene);
    this.camera.fov = 0.61;
    this.camera.minZ = 0.06;
    this.camera.maxZ = 200;
    this.camera.lowerBetaLimit = 0.08;
    this.camera.upperBetaLimit = Math.PI - 0.08;
    this.camera.panningSensibility = 0;
    this.camera.wheelDeltaPercentage = 0.012;
    this.camera.pinchDeltaPercentage = 0.008;
    this.camera.attachControl(canvas, false);

    // ── 조명: 위쪽 하늘빛, 그림자를 만드는 주광, 뒤쪽 테두리광
    const sky = new BABYLON.HemisphericLight("sky", new BABYLON.Vector3(-0.28, 0.9, -0.55), scene);
    sky.intensity = 0.42;
    sky.groundColor = BABYLON.Color3.FromHexString("#2c4148");
    const keyDir = new BABYLON.Vector3(0.45, -0.7, 0.55).normalize();
    const key = this.key = new BABYLON.DirectionalLight("key", keyDir, scene);
    key.position = keyDir.scale(-18);
    key.intensity = 2.3;
    key.diffuse = BABYLON.Color3.FromHexString("#fff3e2");
    const rim = new BABYLON.DirectionalLight("rim", new BABYLON.Vector3(-0.55, 0.15, 0.82), scene);
    rim.intensity = 1.1;
    rim.diffuse = BABYLON.Color3.FromHexString("#9fd8ff");
    this.buildEnvironment();

    // ── 그림자
    this.shadow = new BABYLON.ShadowGenerator(2048, key);
    this.shadow.usePercentageCloserFiltering = true;
    this.shadow.filteringQuality = BABYLON.ShadowGenerator.QUALITY_HIGH;
    this.shadow.bias = 0.0008;
    this.shadow.normalBias = 0.012;
    this.shadow.darkness = 0.28;
    key.autoCalcShadowZBounds = true;

    this.materials = {};
    for (const [element, info] of Object.entries(Chemistry.elements)) this.materials[element] = this.atomMaterial(element, info.color);
    this.bondMaterials = { before: this.bondMaterial("bonds-before"), after: this.bondMaterial("bonds-after") };
    this.highlight = new BABYLON.HighlightLayer("tracked", scene, { mainTextureRatio: 1, blurHorizontalSize: 0.9, blurVerticalSize: 0.9 });
    this.highlight.innerGlow = false;

    this.buildPostEffects();
    this.atoms = new Map();
    this.bonds = [];
    this.groups = [];
    this.angles = [];
    this.labelsVisible = true;
    this.anglesVisible = true;
    this.identity = BABYLON.Matrix.Identity();
    scene.onPointerObservable.add(event => {
      const id = event.pickInfo?.pickedMesh?.metadata?.atomId;
      if (id) onPick(id);
    }, BABYLON.PointerEventTypes.POINTERTAP);
    this.engine.resize();
    this.observer = new ResizeObserver(() => this.resize());
    // 재생 중에 화면을 잡거나 휠을 돌리면 카메라 연출을 멈추고 사용자 조작을 따른다
    const cancel = () => { if (this.cine?.on) this.cine.cancelled = true; };
    canvas.addEventListener("pointerdown", cancel);
    canvas.addEventListener("wheel", cancel, { passive: true });
    this.observer.observe(canvas);
    this.slowFrames = 0;
    this.engine.runRenderLoop(() => {
      const dt = Math.min(0.1, this.engine.getDeltaTime() / 1000);
      this.updateCine(dt);
      this.updateSpaceFill(dt);
      this.drawBonds();
      scene.render();
      this.drawLabels();
      this.watchSpeed();
    });
  }

  // 화면 밖 하늘 공 + 조명판 → 반사 탐침으로 한 번 찍어 환경 반사로 쓴다
  buildEnvironment() {
    const scene = this.scene, meshes = [];
    const skyTex = new BABYLON.DynamicTexture("skytex", { width: 16, height: 256 }, scene, false);
    const g = skyTex.getContext(), grad = g.createLinearGradient(0, 0, 0, 256);
    grad.addColorStop(0, "#f4fbf8"); grad.addColorStop(0.42, "#8fb2ad"); grad.addColorStop(0.55, "#40605f"); grad.addColorStop(1, "#0e1c20");
    g.fillStyle = grad; g.fillRect(0, 0, 16, 256); skyTex.update();
    const skyMat = new BABYLON.StandardMaterial("skymat", scene);
    skyMat.emissiveTexture = skyTex; skyMat.disableLighting = true; skyMat.backFaceCulling = false;
    const skyBall = BABYLON.MeshBuilder.CreateSphere("envsky", { diameter: 80, segments: 24, sideOrientation: BABYLON.Mesh.BACKSIDE }, scene);
    skyBall.material = skyMat; meshes.push(skyBall);
    // 조명판(소프트박스): 위 앞쪽의 큰 흰 판과 옆의 푸른 판 — 공 표면에 길쭉한 반사 하이라이트가 생긴다
    for (const [pos, size, color] of [[[8, 22, -14], [30, 12], "#ffffff"], [[-24, 6, 10], [10, 22], "#9fd2ff"], [[22, -4, 18], [8, 14], "#ffd9b0"]]) {
      const plane = BABYLON.MeshBuilder.CreatePlane("envbox", { width: size[0], height: size[1], sideOrientation: BABYLON.Mesh.DOUBLESIDE }, scene);
      plane.position = BABYLON.Vector3.FromArray(pos);
      plane.lookAt(BABYLON.Vector3.Zero());
      const m = new BABYLON.StandardMaterial("envboxm", scene);
      m.emissiveColor = BABYLON.Color3.FromHexString(color); m.disableLighting = true;
      plane.material = m; meshes.push(plane);
    }
    const probe = new BABYLON.ReflectionProbe("env", 256, scene, true, true);
    probe.refreshRate = BABYLON.RenderTargetTexture.REFRESHRATE_RENDER_ONCE;
    for (const m of meshes) { probe.renderList.push(m); m.isPickable = false; }
    scene.environmentTexture = probe.cubeTexture;
    scene.environmentIntensity = 0.85;
    // 한 번 찍은 뒤에는 장면에서 숨긴다
    probe.cubeTexture.onAfterRenderObservable.addOnce(() => meshes.forEach(m => m.setEnabled(false)));
    this.envMeshes = meshes;
  }

  atomMaterial(name, color) {
    const m = new BABYLON.PBRMaterial(name, this.scene);
    m.albedoColor = BABYLON.Color3.FromHexString(color).toLinearSpace();
    m.metallic = 0;
    m.roughness = 0.3;
    m.clearCoat.isEnabled = true;
    m.clearCoat.intensity = 0.75;
    m.clearCoat.roughness = 0.05;
    m.environmentIntensity = 0.9;
    m.directIntensity = 1.0;
    m.maxSimultaneousLights = 4;
    return m;
  }

  bondMaterial(name) {
    const m = new BABYLON.PBRMaterial(name, this.scene);
    m.albedoColor = BABYLON.Color3.FromHexString("#b7c8c6").toLinearSpace();
    m.metallic = 0.55;
    m.roughness = 0.28;
    m.environmentIntensity = 1.0;
    m.maxSimultaneousLights = 4;
    m.emissiveColor = BABYLON.Color3.Black();
    return m;
  }

  buildPostEffects() {
    const scene = this.scene, cam = [this.camera];
    if (BABYLON.SSAO2RenderingPipeline.IsSupported) {
      const ssao = this.ssao = new BABYLON.SSAO2RenderingPipeline("ssao", scene, { ssaoRatio: 0.75, blurRatio: 1 }, cam, true);
      ssao.radius = 0.75;
      ssao.totalStrength = 1.15;
      ssao.base = 0.12;
      ssao.samples = 16;
      ssao.maxZ = 120;
      ssao.expensiveBlur = true;
    }
    const fx = this.fx = new BABYLON.DefaultRenderingPipeline("fx", true, scene, cam);
    fx.samples = 4;
    fx.imageProcessingEnabled = true;
    const ip = fx.imageProcessing;
    ip.toneMappingEnabled = true;
    ip.toneMappingType = BABYLON.ImageProcessingConfiguration.TONEMAPPING_ACES;
    ip.exposure = 1.25;
    ip.contrast = 1.12;
    ip.vignetteEnabled = true;
    ip.vignetteWeight = 1.6;
    ip.vignetteColor = new BABYLON.Color4(0.02, 0.06, 0.07, 0);
    fx.bloomEnabled = true;
    fx.bloomThreshold = 0.82;
    fx.bloomWeight = 0.22;
    fx.bloomKernel = 48;
    fx.bloomScale = 0.5;
    this.quality = true;
  }

  // 고급 그래픽 켜기/끄기
  setQuality(on) {
    this.quality = on;
    if (this.ssao) {
      if (on) this.scene.postProcessRenderPipelineManager.attachCamerasToRenderPipeline("ssao", this.camera);
      else this.scene.postProcessRenderPipelineManager.detachCamerasFromRenderPipeline("ssao", this.camera);
    }
    this.key.shadowEnabled = on;
    this.fx.bloomEnabled = on;
    this.fx.samples = on ? 4 : 1;
    this.fx.fxaaEnabled = !on;
  }
  // 첫 몇 초 동안 너무 느리면 고급 그래픽을 스스로 끈다
  watchSpeed() {
    if (!this.quality || this.autoChecked) return;
    const t = performance.now();
    this.speedStart ??= t;
    if (t - this.speedStart < 2500) return;
    this.slowFrames = this.engine.getFps() < 24 ? this.slowFrames + 1 : 0;
    if (this.slowFrames > 90) { this.autoChecked = true; this.setQuality(false); this.onQualityAuto?.(); }
    if (t - this.speedStart > 9000) this.autoChecked = true;
  }

  // ── 화면 맞춤: (alpha, beta) 방향에서 볼 때 주어진 원자들이 화면에 꽉 차는 카메라 목표점과 거리
  //    원자를 카메라의 가로·세로 축에 투영해 상자를 잡고, 앞쪽으로 튀어나온 원자만큼 조금 물러난다
  frameFor(alpha, beta, points) {
    const V3 = BABYLON.Vector3;
    if (!points || !points.length) return { target: V3.Zero(), radius: 9 };
    const ratio = this.canvas.clientWidth / Math.max(1, this.canvas.clientHeight);
    const sb = Math.sin(beta), toCam = new V3(Math.cos(alpha) * sb, Math.cos(beta), Math.sin(alpha) * sb);
    const fwd = toCam.scale(-1);
    let right = V3.Cross(V3.Up(), fwd);
    if (right.lengthSquared() < 1e-8) right = new V3(1, 0, 0);
    right.normalize();
    const up = V3.Cross(fwd, right).normalize();
    const c0 = points.reduce((s, q) => s.addInPlace(q.p), V3.Zero()).scale(1 / points.length);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const q of points) {
      const rel = q.p.subtract(c0), x = V3.Dot(rel, right), y = V3.Dot(rel, up);
      x0 = Math.min(x0, x - q.r); x1 = Math.max(x1, x + q.r); y0 = Math.min(y0, y - q.r); y1 = Math.max(y1, y + q.r);
    }
    const target = c0.add(right.scale((x0 + x1) / 2)).add(up.scale((y0 + y1) / 2));
    let front = 0;
    for (const q of points) front = Math.max(front, V3.Dot(q.p.subtract(target), toCam) + q.r);
    const tanH = Math.tan(this.camera.fov / 2);
    const radius = Math.max(((y1 - y0) / 2 + 0.42) / tanH, ((x1 - x0) / 2 + 0.36) / (tanH * ratio)) + front * 0.6;
    return { target, radius };
  }
  points() { return [...this.atoms.values()].map(a => ({ p: a.mesh.position, r: a.radius * a.mesh.scaling.x })); }

  // ── 공간 채움 모형: 원자를 판데르발스 반지름(Bondi)까지 키우고 결합 막대를 감춘다
  static VDW = { H: 1.2, C: 1.7, N: 1.55, O: 1.52, F: 1.47, S: 1.8, Cl: 1.75, I: 1.98 };
  setSpaceFill(on) { this.spaceTarget = on ? 1 : 0; }
  updateSpaceFill(dt) {
    const target = this.spaceTarget || 0;
    if (Math.abs((this.spaceK || 0) - target) < 1e-3) { this.spaceK = target; if (this.spaceDone === target) return; this.spaceDone = target; }
    else { this.spaceK = (this.spaceK || 0) + (target - (this.spaceK || 0)) * Math.min(1, dt * 6); this.spaceDone = null; }
    for (const a of this.atoms.values()) a.mesh.scaling.setAll(1 + (ReactionViewer.VDW[a.element] / a.radius - 1) * this.spaceK);
    if (!this.cine?.on && this.autoFit) { const f = this.frameFor(this.camera.alpha, this.camera.beta, this.points()); this.camera.radius += (f.radius - this.camera.radius) * Math.min(1, dt * 6); }
  }
  // 분자 구조 보기: 가만히 두면 천천히 돈다
  setAutoRotate(on) {
    this.camera.useAutoRotationBehavior = on;
    const b = this.camera.autoRotationBehavior;
    if (b) { b.idleRotationSpeed = 0.32; b.idleRotationWaitTime = 1800; b.idleRotationSpinupTime = 900; b.zoomStopsAnimation = false; }
  }
  setCamera(target, alpha, beta, radius) {
    this.camera.setTarget(target);                 // setTarget 이 각·거리를 다시 계산하므로 먼저 부른 뒤 덮어쓴다
    this.camera.alpha = alpha; this.camera.beta = beta; this.camera.radius = radius;
  }

  resize() {
    this.engine.resize();
    if (!this.model || this.cine?.on) return;
    // 화면 크기가 바뀌면(전체 화면 등) 지금 방향 그대로 다시 꽉 차게
    const f = this.frameFor(this.camera.alpha, this.camera.beta, this.points());
    this.setCamera(f.target, this.camera.alpha, this.camera.beta, f.radius);
  }

  // 기본 시점: 지금 보이는 장면(반응물이면 반응물, 생성물이면 생성물)에 맞춘다
  resetView() {
    const a = ReactionViewer.HOME_ALPHA, b = ReactionViewer.HOME_BETA;
    const f = this.frameFor(a, b, this.points());
    this.setCamera(f.target, a, b, f.radius);
    this.camera.lowerRadiusLimit = 0.25 * f.radius;
    this.camera.upperRadiusLimit = 3 * f.radius;
    this.camera.inertialAlphaOffset = this.camera.inertialBetaOffset = this.camera.inertialRadiusOffset = 0;
  }

  // ── 카메라 연출: 재생하는 동안 진행도에 따라 돌고, 내려다보고, 다가선다
  //    반응물 가까이 → 원자들이 옮겨 가는 동안 옆으로 크게 돌며 위에서 내려다봄
  //    → 결합이 생기는 순간 살짝 밀려 들어감 → 생성물을 감싸며 멈춤
  //    매 순간 원자들이 모두 화면에 들어오게 맞추고 부드럽게 따라간다. 사용자가 화면을 잡으면 연출을 멈춘다
  //    shake: 결합이 생기는 순간의 흔들림 세기 (발열이 클수록 크게, app.js 가 정한다)
  startCine(shake = 0.5) { this.cine = { on: true, cancelled: false, shake, t: 0 }; }
  stopCine() { if (this.cine) this.cine.on = false; }
  updateCine(dt) {
    const c = this.cine;
    if (!c || !c.on || c.cancelled || !this.model) return;
    c.t += dt;
    // 진행도 열쇠 장면:   시작   추적 원자 근접   위로 솟으며 돌기   반대편   결합 직전   결합(쾅)   생성물
    const keys =          [0,     0.14,           0.42,              0.66,    0.82,      0.88,      1];
    const p = this.progress;
    const at = vals => {
      let i = 0; while (i < keys.length - 2 && p > keys[i + 1]) i++;
      const u = Math.max(0, Math.min(1, (p - keys[i]) / (keys[i + 1] - keys[i]))), s = u * u * (3 - 2 * u);
      return vals[i] + (vals[i + 1] - vals[i]) * s;
    };
    const alpha = ReactionViewer.HOME_ALPHA + at([0, -0.55, 0.75, 1.35, 1.1, 0.85, 0.55]);
    const beta = Math.max(0.3, Math.min(Math.PI - 0.3, ReactionViewer.HOME_BETA + at([0, 0.06, -0.72, -0.45, -0.28, -0.22, -0.16])));
    const zoom = at([1.0, 0.66, 1.12, 1.0, 0.86, 0.68, 1.0]);
    // 시작과 결합 순간에는 추적 중인 원자 쪽으로 시선을 끌어당긴다
    const focusW = at([0, 0.55, 0.1, 0.05, 0.2, 0.4, 0.1]);
    const f = this.frameFor(alpha, beta, this.points());
    let goal = f.target;
    const tracked = this.atoms.get(this.selected);
    if (tracked) goal = BABYLON.Vector3.Lerp(f.target, tracked.mesh.position, focusW);
    // 결합이 생기는 순간 짧게 흔들림
    const hit = p > 0.84 && p < 0.95 ? Math.sin(Math.PI * (p - 0.84) / 0.11) : 0;
    const jx = hit * c.shake * 0.045 * Math.sin(c.t * 61), jy = hit * c.shake * 0.035 * Math.sin(c.t * 47 + 1.3);
    const k = 1 - Math.exp(-dt * 5.5), cam = this.camera;
    const target = BABYLON.Vector3.Lerp(cam.target, goal, k);
    this.setCamera(target, cam.alpha + (alpha - cam.alpha) * k + jx, cam.beta + (beta - cam.beta) * k + jy, cam.radius + (f.radius * zoom - cam.radius) * k);
  }

  makeLabel(className, text) {
    const label = document.createElement("span");
    label.className = className;
    label.textContent = text;
    this.overlay.append(label);
    return label;
  }

  load(model) {
    this.highlight.removeAllMeshes();
    for (const atom of this.atoms.values()) atom.mesh.dispose();
    for (const bond of this.bonds) for (const rod of bond.rods) rod.dispose();
    for (const angle of this.angles) angle.line.dispose();
    this.shadow.getShadowMap().renderList = [];
    this.overlay.replaceChildren();
    this.atoms.clear();
    this.bonds = [];
    this.groups = [];
    this.angles = [];
    this.model = model;
    const vec = a => BABYLON.Vector3.FromArray(a);
    for (const [id, atom] of model.before.atoms) {
      const info = Chemistry.elements[atom.element];
      const mesh = BABYLON.MeshBuilder.CreateSphere(id, { diameter: 2 * info.radius, segments: 40 }, this.scene);
      mesh.material = this.materials[atom.element];
      mesh.metadata = { atomId: id };
      mesh.receiveShadows = true;
      this.shadow.addShadowCaster(mesh);
      const label = this.makeLabel("atom-label", Chemistry.atomLabel(id));
      this.atoms.set(id, {
        mesh, label, radius: info.radius, element: atom.element, start: vec(atom.position), end: vec(model.after.atoms.get(id).position),
        offset: vec(model.offsets.get(id) || [0, 0, 0])
      });
    }
    for (const side of ["before", "after"]) {
      for (const bond of model[side].bonds) this.addBond(side, bond);
      for (const group of model[side].groups) {
        this.groups.push({ side, ids: group.ids, label: this.makeLabel("group-label", Chemistry.species[group.speciesKey].formula) });
      }
      for (const shape of model.shapes[side]) if (shape.angleAtoms) this.addAngle(side, shape);
    }
    this.stopCine();
    this.spaceK = this.spaceTarget || 0; this.spaceDone = null;
    for (const a of this.atoms.values()) a.mesh.scaling.setAll(1 + (ReactionViewer.VDW[a.element] / a.radius - 1) * this.spaceK);
    this.setProgress(0);
    this.resetView();
  }

  // 결합 막대. 차수가 정수가 아니면(공명 구조의 평균) 실선 하나 + 점선 하나
  rod(name, length, diameter, dashed) {
    if (!dashed) return BABYLON.MeshBuilder.CreateCylinder(name, { height: length, diameter, tessellation: 24 }, this.scene);
    const pieces = [], n = Math.max(3, Math.round(length / 0.16)), seg = length / (2 * n - 1);
    for (let k = 0; k < n; k++) {
      const p = BABYLON.MeshBuilder.CreateCylinder(name + k, { height: seg, diameter, tessellation: 14 }, this.scene);
      p.position.y = -length / 2 + seg / 2 + 2 * k * seg;
      pieces.push(p);
    }
    return BABYLON.Mesh.MergeMeshes(pieces, true);
  }

  addBond(side, bond) {
    const a = BABYLON.Vector3.FromArray(this.model[side].atoms.get(bond.a).position);
    const b = BABYLON.Vector3.FromArray(this.model[side].atoms.get(bond.b).position);
    const direction = b.subtract(a);
    const length = direction.length();
    direction.normalize();
    const middle = BABYLON.Vector3.Center(a, b);
    const whole = Math.floor(bond.order + 1e-9), partial = bond.order - whole > 1e-6;
    const count = whole + (partial ? 1 : 0);
    const rods = [];
    for (let i = 0; i < count; i++) {
      const diameter = count === 1 ? 0.1 : 0.06;
      const rod = this.rod(side + "-" + bond.a + "-" + bond.b + "-" + i, length, diameter, partial && i === count - 1);
      rod.isPickable = false;
      rod.material = this.bondMaterials[side];
      rod.receiveShadows = true;
      this.shadow.addShadowCaster(rod);
      rod.rotationQuaternion = BABYLON.Quaternion.Identity();
      BABYLON.Quaternion.FromUnitVectorsToRef(BABYLON.Axis.Y, direction, rod.rotationQuaternion);
      rod.position.copyFrom(middle);
      rods.push(rod);
    }
    this.bonds.push({ side, rods, direction, middle });
  }

  // 결합각: 그 분자 종류의 첫 분자에 호와 각도
  addAngle(side, shape) {
    const group = this.model[side].groups.find(g => g.speciesKey === shape.key);
    const [a, origin, b] = shape.angleAtoms.map(i => BABYLON.Vector3.FromArray(this.model[side].atoms.get(group.ids[i]).position));
    const first = a.subtract(origin).normalize(), last = b.subtract(origin).normalize();
    const angle = Math.acos(Math.max(-1, Math.min(1, BABYLON.Vector3.Dot(first, last))));
    let dir;
    if (Math.PI - angle < 1e-3) {
      const side2 = BABYLON.Vector3.Cross(first, new BABYLON.Vector3(0, 0, 1));
      const up = side2.lengthSquared() > 1e-6 ? side2.normalize() : new BABYLON.Vector3(0, 1, 0);
      dir = t => first.scale(Math.cos(t * Math.PI)).add(up.scale(Math.sin(t * Math.PI)));
    } else {
      dir = t => first.scale(Math.sin((1 - t) * angle)).add(last.scale(Math.sin(t * angle))).scale(1 / Math.sin(angle));
    }
    const points = Array.from({ length: 41 }, (_, i) => origin.add(dir(i / 40).scale(0.5)));
    const line = BABYLON.MeshBuilder.CreateLines("angle-" + side + shape.key, { points }, this.scene);
    line.isPickable = false;
    line.color = BABYLON.Color3.FromHexString("#ffcf75");
    this.angles.push({ side, line, anchor: origin.add(dir(0.5).scale(0.78)),
      label: this.makeLabel("angle-label", shape.angle.toFixed(1) + "°") });
  }

  setSelection(id) {
    this.selected = id;
    this.highlight.removeAllMeshes();
    for (const [otherId, atom] of this.atoms) {
      const selected = otherId === id;
      if (selected) this.highlight.addMesh(atom.mesh, BABYLON.Color3.FromHexString("#ffcf6a"));
      atom.label.classList.toggle("tracked", selected);
    }
  }

  setProgress(value) {
    this.progress = Math.max(0, Math.min(1, value));
    const smooth = x => { const u = Math.max(0, Math.min(1, x)); return u * u * (3 - 2 * u); };
    // 결합 막대는 분자 구조가 고정된 양 끝에서만 보인다.
    this.beforeOpacity = 1 - smooth(this.progress / 0.18);
    this.afterOpacity = smooth((this.progress - 0.82) / 0.18);
    // 끊어지는 결합은 주황으로, 새로 생기는 결합은 청록으로 잠깐 빛난다
    const breakGlow = this.progress > 0 && this.progress < 0.18 ? Math.sin(Math.PI * this.progress / 0.18) : 0;
    const formGlow = this.progress > 0.82 && this.progress < 1 ? Math.sin(Math.PI * (this.progress - 0.82) / 0.18) : 0;
    this.bondMaterials.before.emissiveColor.set(1.0 * breakGlow, 0.45 * breakGlow, 0.12 * breakGlow);
    this.bondMaterials.after.emissiveColor.set(0.15 * formGlow, 0.85 * formGlow, 0.95 * formGlow);
    const t = smooth((this.progress - 0.18) / 0.64);
    const displacement = Math.sin(Math.PI * t);
    for (const atom of this.atoms.values()) {
      BABYLON.Vector3.LerpToRef(atom.start, atom.end, t, atom.mesh.position);
      atom.mesh.position.addInPlace(atom.offset.scale(displacement));
    }
    for (const a of this.angles) a.line.setEnabled(this.anglesVisible && (a.side === "before" ? this.progress === 0 : this.progress === 1));
  }

  drawBonds() {
    const eye = this.camera.position;
    for (const bond of this.bonds) {
      const opacity = (bond.side === "before" ? this.beforeOpacity : this.afterOpacity) * (1 - (this.spaceK || 0));
      let normal;
      if (bond.rods.length > 1 && opacity > 0) {
        normal = BABYLON.Vector3.Cross(bond.direction, eye.subtract(bond.middle));
        if (normal.lengthSquared() < 1e-8) {
          const axis = Math.abs(bond.direction.y) < 0.9 ? BABYLON.Axis.Y : BABYLON.Axis.X;
          normal = BABYLON.Vector3.Cross(bond.direction, axis);
        }
        normal.normalize();
      }
      bond.rods.forEach((rod, i) => {
        rod.setEnabled(opacity > 0.001);
        rod.visibility = opacity;
        if (normal) {
          const shift = (i - (bond.rods.length - 1) / 2) * 0.115;
          rod.position.copyFrom(bond.middle).addInPlace(normal.scale(shift));
        }
      });
    }
  }

  drawLabels() {
    if (!this.model) return;
    const width = this.canvas.clientWidth, height = this.canvas.clientHeight;
    const viewport = new BABYLON.Viewport(0, 0, width, height);
    const matrix = this.scene.getTransformMatrix();
    const project = p => BABYLON.Vector3.Project(p, this.identity, matrix, viewport);
    const positionLabel = (label, x, y) => {
      label.style.transform = "translate(" + x.toFixed(1) + "px," + y.toFixed(1) + "px) translate(-50%,-50%)";
    };
    const eye = this.camera.position;
    const focal = height / (2 * Math.tan(this.camera.fov / 2));
    for (const atom of this.atoms.values()) {
      const point = atom.mesh.position;
      atom.screen = project(point);
      const ray = point.subtract(eye);
      const depth = ray.length();
      atom.screenRadius = atom.radius * focal / depth;
      atom.label.hidden = !this.labelsVisible || atom.screen.z < 0 || atom.screen.z > 1;
      if (atom.label.hidden) continue;
      ray.scaleInPlace(1 / depth);
      // 뒤쪽 원자의 글자가 앞쪽 원자 위에 비치지 않게 한다.
      for (const other of this.atoms.values()) {
        if (other === atom) continue;
        const relative = other.mesh.position.subtract(eye);
        const along = BABYLON.Vector3.Dot(relative, ray);
        if (along > 0 && along < depth && relative.lengthSquared() - along * along < other.radius ** 2) {
          atom.label.hidden = true;
          break;
        }
      }
      positionLabel(atom.label, atom.screen.x, atom.screen.y);
    }
    for (const group of this.groups) {
      const opacity = group.side === "before" ? this.beforeOpacity : this.afterOpacity;
      group.label.hidden = opacity < 0.45 || this.model.kind === "molecule";   // 분자 보기에서는 제목에 이미 분자식이 있다
      if (group.label.hidden) continue;
      const members = group.ids.map(id => this.atoms.get(id));
      const x = members.reduce((sum, atom) => sum + atom.screen.x, 0) / members.length;
      const bottom = Math.max(...members.map(atom => atom.screen.y + atom.screenRadius));
      group.label.style.opacity = opacity;
      positionLabel(group.label, x, bottom + 13);
    }
    for (const a of this.angles) {
      a.label.hidden = !a.line.isEnabled();
      if (!a.label.hidden) { const p = project(a.anchor); positionLabel(a.label, p.x, p.y); }
    }
  }
}

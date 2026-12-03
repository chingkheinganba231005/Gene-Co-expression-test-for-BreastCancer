import { useEffect, useRef } from "react";
import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import type { NetworkSpec } from "../engine/types";

/** 3D co-expression network of module hub genes; node size and glow = the patient's own within-sample rank.
 *  Module names float over their clusters; pointing at or tapping a dot shows the gene. */
export default function Network3D({ net, ranks, focus, reduced, names }: {
  net: NetworkSpec; ranks?: Float64Array; focus: string | null; reduced: boolean; names: Record<string, string>;
}) {
  const host = useRef<HTMLDivElement>(null);
  const api = useRef<{ setFocus: (m: string | null) => void; setRanks: (r?: Float64Array) => void } | null>(null);

  useEffect(() => {
    const el = host.current!;
    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 1.5));
    el.appendChild(renderer.domElement);
    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(42, 1, 0.1, 200);
    camera.position.set(0, 3, 34);
    const controls = new OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.06;
    controls.enablePan = false;
    controls.minDistance = 12;
    controls.maxDistance = 56;
    controls.autoRotate = !reduced;
    controls.autoRotateSpeed = 0.6;

    const color = new Map(net.modules.map((m) => [m.id, new THREE.Color(m.color)]));
    const N = net.nodes.length;
    const geo = new THREE.SphereGeometry(0.22, 20, 14);
    const mat = new THREE.MeshBasicMaterial({ toneMapped: false });
    const mesh = new THREE.InstancedMesh(geo, mat, N);
    const halo = new THREE.InstancedMesh(new THREE.SphereGeometry(0.22, 12, 10),
      new THREE.MeshBasicMaterial({ transparent: true, opacity: 0.16, depthWrite: false, blending: THREE.AdditiveBlending, toneMapped: false }), N);
    scene.add(halo, mesh);

    const pos = new Float32Array(net.edges.length * 6);
    const col = new Float32Array(net.edges.length * 6);
    net.edges.forEach(([a, b], i) => {
      pos.set([...net.nodes[a].pos, ...net.nodes[b].pos], i * 6);
    });
    const lg = new THREE.BufferGeometry();
    lg.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    lg.setAttribute("color", new THREE.BufferAttribute(col, 3));
    const lines = new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.55, depthWrite: false, blending: THREE.AdditiveBlending }));
    scene.add(lines);

    // animated state: per-node current/target scale and brightness
    const cur = new Float32Array(N).fill(0), tgt = new Float32Array(N).fill(1);
    const bri = new Float32Array(N).fill(0.75), briT = new Float32Array(N).fill(0.75);
    let focusM: string | null = null;
    const m4 = new THREE.Matrix4(), c = new THREE.Color();
    const apply = (rk?: Float64Array) => {
      net.nodes.forEach((nd, i) => {
        const r = rk ? rk[i] : NaN;
        const level = Number.isNaN(r) ? 0.55 : r;          // patient's rank of this gene within the sample
        const dim = focusM && nd.module !== focusM ? 0.18 : 1;
        tgt[i] = (0.55 + 1.25 * level ** 2) * (focusM && nd.module === focusM ? 1.25 : 1);
        briT[i] = (0.35 + 0.75 * level) * dim;
      });
    };
    api.current = { setFocus: (m) => { focusM = m; apply(lastRanks); }, setRanks: (r) => { lastRanks = r; apply(r); } };
    let lastRanks = ranks;
    apply(ranks);

    // ---- module name labels and the gene tooltip (plain DOM, moved every frame)
    const overlay = document.createElement("div");
    overlay.className = "net-overlay";
    el.appendChild(overlay);
    const centroids = net.modules.map((m) => {
      const ns = net.nodes.filter((n) => n.module === m.id);
      const c = new THREE.Vector3();
      ns.forEach((n) => c.add(new THREE.Vector3(...n.pos)));
      return { id: m.id, c: c.divideScalar(Math.max(ns.length, 1)), color: m.color };
    });
    const labels = centroids.map((m) => {
      const d = document.createElement("div");
      d.className = "net-label";
      d.textContent = names[m.id] ?? m.id;
      d.style.setProperty("--c", m.color);
      overlay.appendChild(d);
      return d;
    });
    const tip = document.createElement("div");
    tip.className = "net-tip";
    tip.style.display = "none";
    overlay.appendChild(tip);
    let picked = -1;
    const v = new THREE.Vector3();
    const project = (p: THREE.Vector3 | [number, number, number]) => {
      if (Array.isArray(p)) v.set(p[0], p[1], p[2]); else v.copy(p);
      v.project(camera);
      return { x: (v.x * 0.5 + 0.5) * el.clientWidth, y: (-v.y * 0.5 + 0.5) * el.clientHeight, z: v.z };
    };
    const nearest = (x: number, y: number) => {
      let best = -1, bd = 22 * 22;
      net.nodes.forEach((nd, i) => {
        const q = project(nd.pos);
        const d = (q.x - x) ** 2 + (q.y - y) ** 2;
        if (q.z < 1 && d < bd) { bd = d; best = i; }
      });
      return best;
    };
    const showTip = (i: number) => {
      picked = i;
      controls.autoRotate = i < 0 && !reduced;
      if (i < 0) { tip.style.display = "none"; return; }
      const nd = net.nodes[i];
      const r = lastRanks ? lastRanks[i] : NaN;
      const level = !lastRanks ? "" : Number.isNaN(r) ? "Not measured in this sample" : `More active than ${Math.round(r * 100)}% of this sample's genes`;
      tip.innerHTML = "";
      const b = document.createElement("b"); b.textContent = nd.symbol;
      const m = document.createElement("span"); m.textContent = names[nd.module] ?? nd.module;
      tip.append(b, m);
      if (level) { const l = document.createElement("span"); l.textContent = level; tip.append(l); }
      tip.style.display = "flex";
    };
    let down: { x: number; y: number } | null = null;
    const local = (e: PointerEvent) => { const b = el.getBoundingClientRect(); return { x: e.clientX - b.left, y: e.clientY - b.top }; };
    const onDown = (e: PointerEvent) => { down = local(e); };
    const onUp = (e: PointerEvent) => {
      const p = local(e);
      if (down && Math.hypot(p.x - down.x, p.y - down.y) < 6) showTip(nearest(p.x, p.y));
      down = null;
    };
    const onMove = (e: PointerEvent) => {
      if (e.pointerType !== "mouse" || e.buttons) return;
      const p = local(e);
      const i = nearest(p.x, p.y);
      if (i !== picked) showTip(i);
      renderer.domElement.style.cursor = i >= 0 ? "pointer" : "grab";
    };
    const onLeave = (e: PointerEvent) => { if (e.pointerType === "mouse") showTip(-1); };
    renderer.domElement.addEventListener("pointerdown", onDown);
    renderer.domElement.addEventListener("pointerup", onUp);
    renderer.domElement.addEventListener("pointermove", onMove);
    renderer.domElement.addEventListener("pointerleave", onLeave);

    const resize = () => {
      const w = el.clientWidth, h = el.clientHeight;
      renderer.setSize(w, h, false);
      camera.aspect = w / Math.max(h, 1);
      camera.updateProjectionMatrix();
      // keep the whole map in view on narrow panels (radius ~13 around the centre)
      const half = Math.atan(Math.tan((camera.fov * Math.PI) / 360) * Math.min(1, camera.aspect));
      camera.position.setLength(Math.max(34, 13 / Math.tan(half)));
    };
    const ro = new ResizeObserver(resize);
    ro.observe(el);
    resize();

    let raf = 0, visible = true, t0 = performance.now();
    // stop drawing while the map is scrolled out of view (phone layout), so the rest of the page stays light
    const io = new IntersectionObserver(([e]) => {
      const was = visible;
      visible = e.isIntersecting;
      if (visible && !was) raf = requestAnimationFrame(tick);
    });
    io.observe(el);
    const tick = () => {
      if (!visible) return;
      const t = (performance.now() - t0) / 1000;
      const k = reduced ? 1 : 0.09;
      for (let i = 0; i < N; i++) {
        cur[i] += (tgt[i] - cur[i]) * k;
        bri[i] += (briT[i] - bri[i]) * k;
        const nd = net.nodes[i];
        const pulse = reduced ? 1 : 1 + 0.06 * Math.sin(t * 1.6 + i * 0.7);
        const s = cur[i] * pulse;
        m4.makeScale(s, s, s).setPosition(nd.pos[0], nd.pos[1], nd.pos[2]);
        mesh.setMatrixAt(i, m4);
        m4.makeScale(s * 2.6, s * 2.6, s * 2.6).setPosition(nd.pos[0], nd.pos[1], nd.pos[2]);
        halo.setMatrixAt(i, m4);
        c.copy(color.get(nd.module)!).multiplyScalar(bri[i] * 1.15);
        mesh.setColorAt(i, c);
        halo.setColorAt(i, c);
      }
      net.edges.forEach(([a, b], e) => {
        const ca = color.get(net.nodes[a].module)!;
        const w = 0.25 * Math.min(bri[a], bri[b]);
        col.set([ca.r * w, ca.g * w, ca.b * w, ca.r * w, ca.g * w, ca.b * w], e * 6);
      });
      lg.attributes.color.needsUpdate = true;
      mesh.instanceMatrix.needsUpdate = halo.instanceMatrix.needsUpdate = true;
      if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
      if (halo.instanceColor) halo.instanceColor.needsUpdate = true;
      controls.update();
      renderer.render(scene, camera);
      centroids.forEach((m, j) => {
        const q = project(m.c);
        const show = !focusM || focusM === m.id;
        labels[j].style.transform = `translate(${q.x.toFixed(1)}px, ${(q.y - 4).toFixed(1)}px) translate(-50%, -100%)`;
        labels[j].style.opacity = show ? (q.z < 1 ? "1" : "0") : "0.15";
      });
      if (picked >= 0) {
        const q = project(net.nodes[picked].pos);
        const tw = tip.offsetWidth, th = tip.offsetHeight;
        const tx = Math.max(6, Math.min(q.x - tw / 2, el.clientWidth - tw - 6));
        const ty = q.y - 12 - th < 6 ? q.y + 14 : q.y - 12 - th;
        tip.style.transform = `translate(${tx.toFixed(1)}px, ${ty.toFixed(1)}px)`;
      }
      raf = requestAnimationFrame(tick);
    };
    tick();
    return () => {
      cancelAnimationFrame(raf);
      io.disconnect();
      ro.disconnect();
      controls.dispose();
      renderer.dispose();
      el.removeChild(renderer.domElement);
      el.removeChild(overlay);
    };
  }, [net, reduced, names]); // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => { api.current?.setRanks(ranks); }, [ranks]);
  useEffect(() => { api.current?.setFocus(focus); }, [focus]);
  return <div ref={host} style={{ position: "absolute", inset: 0 }} aria-label="3D co-expression network of module hub genes" role="img" />;
}

import { useEffect, useRef } from "react";
import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import type { NetworkSpec } from "../engine/types";

/** 3D co-expression network of module hub genes; node glow = the patient's own within-sample rank. */
export default function Network3D({ net, ranks, focus, reduced }: {
  net: NetworkSpec; ranks?: Float64Array; focus: string | null; reduced: boolean;
}) {
  const host = useRef<HTMLDivElement>(null);
  const api = useRef<{ setFocus: (m: string | null) => void; setRanks: (r?: Float64Array) => void } | null>(null);

  useEffect(() => {
    const el = host.current!;
    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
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

    const resize = () => {
      const w = el.clientWidth, h = el.clientHeight;
      renderer.setSize(w, h, false);
      camera.aspect = w / Math.max(h, 1);
      camera.updateProjectionMatrix();
    };
    const ro = new ResizeObserver(resize);
    ro.observe(el);
    resize();

    let raf = 0, t0 = performance.now();
    const tick = () => {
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
      raf = requestAnimationFrame(tick);
    };
    tick();
    return () => {
      cancelAnimationFrame(raf);
      ro.disconnect();
      controls.dispose();
      renderer.dispose();
      el.removeChild(renderer.domElement);
    };
  }, [net, reduced]); // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => { api.current?.setRanks(ranks); }, [ranks]);
  useEffect(() => { api.current?.setFocus(focus); }, [focus]);
  return <div ref={host} style={{ position: "absolute", inset: 0 }} aria-label="3D co-expression network of module hub genes" role="img" />;
}

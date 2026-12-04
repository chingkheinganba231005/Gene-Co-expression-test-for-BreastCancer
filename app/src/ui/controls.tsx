import { AnimatePresence, motion, useDragControls } from "framer-motion";
import { useEffect, useId, useLayoutEffect, useRef, useState, type ReactNode } from "react";
import { createPortal } from "react-dom";

export const spring = { type: "spring", stiffness: 420, damping: 34 } as const;
export const soft = { type: "spring", stiffness: 160, damping: 22 } as const;
/** Things that open on a tap: short and predictable, so they never feel slow. */
export const quick = { duration: 0.16, ease: [0.2, 0.8, 0.2, 1] } as const;

export function Segmented<T extends string>({ value, options, onChange, label }: {
  value: T; options: { value: T; label: string }[]; onChange: (v: T) => void; label: string;
}) {
  const id = useId();
  const i = Math.max(0, options.findIndex((o) => o.value === value));
  return (
    <div className="segmented" role="tablist" aria-label={label}>
      <motion.div className="thumb" layout transition={spring}
        style={{ left: `calc(${(100 / options.length) * i}% + 2px)`, width: `calc(${100 / options.length}% - 4px)` }}
        layoutId={`thumb-${id}`} />
      {options.map((o) => (
        <motion.button key={o.value} role="tab" aria-selected={o.value === value} whileTap={{ scale: 0.96 }}
          onClick={() => onChange(o.value)}>{o.label}</motion.button>
      ))}
    </div>
  );
}

export function Toggle({ on, onChange, label }: { on: boolean; onChange: (v: boolean) => void; label: string }) {
  return (
    <div className="toggle-row">
      <span>{label}</span>
      <motion.button className={`toggle ${on ? "on" : ""}`} role="switch" aria-checked={on} aria-label={label}
        onClick={() => onChange(!on)} whileTap={{ scale: 0.95 }} layout transition={spring}>
        <motion.span className="knob" animate={{ left: on ? 22 : 2 }} transition={spring} />
      </motion.button>
    </div>
  );
}

export function Button({ children, kind = "primary", large, onClick, disabled }: {
  children: ReactNode; kind?: "primary" | "secondary"; large?: boolean; onClick?: () => void; disabled?: boolean;
}) {
  return (
    <motion.button className={`btn ${kind} ${large ? "large" : ""}`} onClick={onClick} disabled={disabled}
      whileHover={{ scale: 1.02 }} whileTap={{ scale: 0.96 }} transition={spring}
      style={disabled ? { opacity: 0.45 } : undefined}>
      {children}
    </motion.button>
  );
}

export function Sheet({ open, onClose, children }: { open: boolean; onClose: () => void; children: ReactNode }) {
  // Dragging starts only on the handle, so taps and scrolling inside the sheet are never taken as a drag.
  const drag = useDragControls();
  useEffect(() => {
    if (!open) return;
    const key = (e: KeyboardEvent) => e.key === "Escape" && onClose();
    document.addEventListener("keydown", key);
    return () => document.removeEventListener("keydown", key);
  }, [open, onClose]);
  return (
    <AnimatePresence>
      {open && (
        <>
          <motion.div className="scrim" onClick={onClose} initial={{ opacity: 0 }} animate={{ opacity: 1 }} exit={{ opacity: 0 }} transition={{ duration: 0.2 }} />
          <motion.div className="sheet" role="dialog" aria-modal="true"
            initial={{ y: "100%", x: "-50%" }} animate={{ y: 0, x: "-50%" }} exit={{ y: "100%", x: "-50%", transition: { duration: 0.2, ease: [0.4, 0, 1, 1] } }}
            transition={{ type: "spring", stiffness: 520, damping: 44 }}
            drag="y" dragListener={false} dragControls={drag} dragConstraints={{ top: 0, bottom: 0 }} dragElastic={{ top: 0, bottom: 0.6 }}
            onDragEnd={(_, i) => { if (i.offset.y > 100 || i.velocity.y > 500) onClose(); }}>
            <div className="grab-zone" onPointerDown={(e) => drag.start(e)}><div className="grabber" /></div>
            {children}
          </motion.div>
        </>
      )}
    </AnimatePresence>
  );
}

/** Small "i" button that opens a popover. It closes on a tap anywhere else, on Escape or on scroll. */
export function Info({ children, wide, label = "More information" }: { children: ReactNode; wide?: boolean; label?: string }) {
  const [open, setOpen] = useState(false);
  const btn = useRef<HTMLButtonElement>(null);
  const pop = useRef<HTMLDivElement>(null);
  const [pos, setPos] = useState<{ left: number; top: number; below: boolean; max: number } | null>(null);
  const width = wide ? 380 : 300;

  useLayoutEffect(() => {
    if (!open || !btn.current) return;
    const b = btn.current.getBoundingClientRect();
    const vw = window.innerWidth, vh = window.innerHeight;
    const w = Math.min(width, vw - 24);
    const left = Math.max(12, Math.min(b.left + b.width / 2 - w / 2, vw - w - 12));
    const h = pop.current?.scrollHeight ?? 200;
    const roomBelow = vh - b.bottom - 20, roomAbove = b.top - 20;
    const below = h <= roomBelow || (h > roomAbove && roomBelow >= roomAbove);
    const max = Math.min(h, below ? roomBelow : roomAbove);
    setPos({ left, top: below ? b.bottom + 8 : b.top - 8 - max, below, max });
  }, [open, width]);

  useEffect(() => {
    if (!open) return;
    const away = (e: PointerEvent) => {
      if (!pop.current?.contains(e.target as Node) && !btn.current?.contains(e.target as Node)) setOpen(false);
    };
    const key = (e: KeyboardEvent) => e.key === "Escape" && setOpen(false);
    const close = () => setOpen(false);
    document.addEventListener("pointerdown", away, true);
    document.addEventListener("keydown", key);
    window.addEventListener("resize", close);
    document.addEventListener("scroll", close, true);
    return () => {
      document.removeEventListener("pointerdown", away, true);
      document.removeEventListener("keydown", key);
      window.removeEventListener("resize", close);
      document.removeEventListener("scroll", close, true);
    };
  }, [open]);

  return (
    <>
      <motion.button ref={btn} className="info" aria-label={label} aria-expanded={open}
        onClick={(e) => { e.stopPropagation(); setOpen((o) => !o); if (open) setPos(null); }} whileTap={{ scale: 0.9 }}>i</motion.button>
      {createPortal(
        <AnimatePresence onExitComplete={() => setPos(null)}>
          {open && (
            <motion.div ref={pop} className="popover" role="dialog" aria-label={label}
              initial={{ opacity: 0, scale: 0.97 }} animate={{ opacity: pos ? 1 : 0, scale: pos ? 1 : 0.97 }} exit={{ opacity: 0, scale: 0.98, transition: { duration: 0.1 } }}
              transition={quick}
              style={{ position: "fixed", width: `min(${width}px, calc(100vw - 24px))`, left: pos?.left ?? -9999, top: pos?.top ?? 0, maxHeight: pos?.max,
                transformOrigin: pos?.below === false ? "bottom center" : "top center" }}>
              {children}
            </motion.div>
          )}
        </AnimatePresence>,
        document.body,
      )}
    </>
  );
}

/** A row that opens in place to show more, like a disclosure row in Settings. */
export function Disclosure({ head, children, open, onToggle, onHover }: {
  head: ReactNode; children: ReactNode; open: boolean; onToggle: () => void; onHover?: (on: boolean) => void;
}) {
  const ref = useRef<HTMLDivElement>(null);
  useEffect(() => {
    if (!open) return;
    const t = setTimeout(() => ref.current?.scrollIntoView({ block: "nearest", behavior: "smooth" }), 200);
    return () => clearTimeout(t);
  }, [open]);
  return (
    <div ref={ref} className={`disc ${open ? "open" : ""}`} onMouseEnter={() => onHover?.(true)} onMouseLeave={() => onHover?.(false)}>
      <button className="disc-head" aria-expanded={open} onClick={onToggle}>
        {head}
        <motion.span className="chev" animate={{ rotate: open ? 90 : 0 }} transition={quick} aria-hidden>{Icon.chevron}</motion.span>
      </button>
      <AnimatePresence initial={false}>
        {open && (
          <motion.div className="disc-body" initial={{ height: 0, opacity: 0 }} animate={{ height: "auto", opacity: 1 }}
            exit={{ height: 0, opacity: 0 }} transition={{ duration: 0.18, ease: [0.2, 0.8, 0.2, 1] }}>
            <div className="disc-inner">{children}</div>
          </motion.div>
        )}
      </AnimatePresence>
    </div>
  );
}

/** Plain text with blank-line paragraphs. */
export function Paras({ text }: { text: string }) {
  return <>{text.split("\n\n").map((t, i) => <p key={i}>{t}</p>)}</>;
}

const P = { fill: "none", stroke: "currentColor", strokeWidth: 1.8, strokeLinecap: "round", strokeLinejoin: "round" } as const;
export const Icon = {
  analyse: <svg viewBox="0 0 24 24" {...P}><path d="M14 3H7a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V8z" /><path d="M14 3v5h5" /><path d="M8.5 15.5l2-3 2 2 3-4.5" /></svg>,
  result: <svg viewBox="0 0 24 24" {...P}><path d="M4.5 16a8 8 0 1 1 15 0" /><path d="M12 16l4-5" /><circle cx="12" cy="16" r="1.2" fill="currentColor" /></svg>,
  relapse: <svg viewBox="0 0 24 24" {...P}><path d="M4 19h16" /><path d="M5 15c3-.2 4.5-6 7-6s3 3.5 7-1" /><path d="M16.5 6.5L19 8l-1.2 2.7" /></svg>,
  modules: <svg viewBox="0 0 24 24" {...P}><circle cx="6" cy="7" r="2.3" /><circle cx="18" cy="6" r="2.3" /><circle cx="12" cy="17" r="2.3" /><circle cx="19" cy="16" r="1.6" /><path d="M8 8.2l2.8 6.8M16 7.6l-3 7.3M8.3 6.8l7.4-.6M14.2 17l3.2-.6" /></svg>,
  markers: <svg viewBox="0 0 24 24" {...P}><rect x="3.5" y="9" width="17" height="7" rx="3.5" transform="rotate(-35 12 12.5)" /><path d="M10 8.5l4.2 6" /></svg>,
  model: <svg viewBox="0 0 24 24" {...P}><circle cx="12" cy="12" r="9" /><path d="M12 11v6" /><circle cx="12" cy="7.6" r=".9" fill="currentColor" /></svg>,
  upload: <svg viewBox="0 0 24 24" width="34" height="34" {...P} strokeWidth={2}><path d="M12 16V4" /><path d="M7 9l5-5 5 5" /><path d="M5 20h14" /></svg>,
  pause: <svg viewBox="0 0 24 24" width="30" height="30" {...P} strokeWidth={2.2}><path d="M9 6v12M15 6v12" /></svg>,
  chevron: <svg viewBox="0 0 24 24" width="14" height="14" {...P} strokeWidth={2.4}><path d="M9 6l6 6-6 6" /></svg>,
  help: <svg viewBox="0 0 24 24" {...P}><circle cx="12" cy="12" r="9" /><path d="M9.6 9.3a2.5 2.5 0 0 1 4.8.9c0 1.7-2.4 2.2-2.4 3.8" /><circle cx="12" cy="17.2" r=".9" fill="currentColor" /></svg>,
  download: <svg viewBox="0 0 24 24" width="17" height="17" {...P} strokeWidth={2}><path d="M12 4v11" /><path d="M7.5 10.5L12 15l4.5-4.5" /><path d="M5 20h14" /></svg>,
  check: <svg viewBox="0 0 24 24" width="15" height="15" {...P} strokeWidth={2.4}><path d="M5 12.5l4.5 4.5L19 7.5" /></svg>,
  cross: <svg viewBox="0 0 24 24" width="15" height="15" {...P} strokeWidth={2.4}><path d="M6.5 6.5l11 11M17.5 6.5l-11 11" /></svg>,
  warn: <svg viewBox="0 0 24 24" width="14" height="14" {...P} strokeWidth={2.2}><path d="M12 4l9 16H3z" /><path d="M12 10v4" /><circle cx="12" cy="17" r=".8" fill="currentColor" /></svg>,
};

import { AnimatePresence, motion } from "framer-motion";
import { useId, useState, type ReactNode } from "react";

export const spring = { type: "spring", stiffness: 420, damping: 34 } as const;
export const soft = { type: "spring", stiffness: 160, damping: 22 } as const;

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
  return (
    <AnimatePresence>
      {open && (
        <>
          <motion.div className="scrim" onClick={onClose} initial={{ opacity: 0 }} animate={{ opacity: 1 }} exit={{ opacity: 0 }} />
          <motion.div className="sheet" role="dialog" aria-modal="true"
            initial={{ y: "100%", x: "-50%" }} animate={{ y: 0, x: "-50%" }} exit={{ y: "100%", x: "-50%" }}
            transition={{ type: "spring", stiffness: 300, damping: 32 }}
            drag="y" dragConstraints={{ top: 0, bottom: 0 }} dragElastic={{ top: 0, bottom: 0.6 }}
            onDragEnd={(_, i) => { if (i.offset.y > 120) onClose(); }}>
            <div className="grabber" />
            {children}
          </motion.div>
        </>
      )}
    </AnimatePresence>
  );
}

/** Small "i" button that reveals a popover; details on demand, never all at once. */
export function Info({ children, align = "center" }: { children: ReactNode; align?: "center" | "left" }) {
  const [open, setOpen] = useState(false);
  return (
    <span style={{ position: "relative", display: "inline-block" }}>
      <motion.button className="info" aria-label="More information" aria-expanded={open}
        onClick={() => setOpen((o) => !o)} whileTap={{ scale: 0.9 }}>i</motion.button>
      <AnimatePresence>
        {open && (
          <motion.div className="popover" role="note" onClick={() => setOpen(false)}
            initial={{ opacity: 0, scale: 0.92, y: 6 }} animate={{ opacity: 1, scale: 1, y: 0 }} exit={{ opacity: 0, scale: 0.95 }}
            transition={spring}
            style={{ top: 26, ...(align === "center" ? { left: -141 } : { left: -10 }), transformOrigin: "top center" }}>
            {children}
          </motion.div>
        )}
      </AnimatePresence>
    </span>
  );
}

const P = { fill: "none", stroke: "currentColor", strokeWidth: 1.8, strokeLinecap: "round", strokeLinejoin: "round" } as const;
export const Icon = {
  analyse: <svg viewBox="0 0 24 24" {...P}><path d="M14 3H7a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V8z" /><path d="M14 3v5h5" /><path d="M8.5 15.5l2-3 2 2 3-4.5" /></svg>,
  result: <svg viewBox="0 0 24 24" {...P}><path d="M4.5 16a8 8 0 1 1 15 0" /><path d="M12 16l4-5" /><circle cx="12" cy="16" r="1.2" fill="currentColor" /></svg>,
  modules: <svg viewBox="0 0 24 24" {...P}><circle cx="6" cy="7" r="2.3" /><circle cx="18" cy="6" r="2.3" /><circle cx="12" cy="17" r="2.3" /><circle cx="19" cy="16" r="1.6" /><path d="M8 8.2l2.8 6.8M16 7.6l-3 7.3M8.3 6.8l7.4-.6M14.2 17l3.2-.6" /></svg>,
  markers: <svg viewBox="0 0 24 24" {...P}><rect x="3.5" y="9" width="17" height="7" rx="3.5" transform="rotate(-35 12 12.5)" /><path d="M10 8.5l4.2 6" /></svg>,
  model: <svg viewBox="0 0 24 24" {...P}><circle cx="12" cy="12" r="9" /><path d="M12 11v6" /><circle cx="12" cy="7.6" r=".9" fill="currentColor" /></svg>,
  upload: <svg viewBox="0 0 24 24" width="34" height="34" {...P} strokeWidth={2}><path d="M12 16V4" /><path d="M7 9l5-5 5 5" /><path d="M5 20h14" /></svg>,
  pause: <svg viewBox="0 0 24 24" width="30" height="30" {...P} strokeWidth={2.2}><path d="M9 6v12M15 6v12" /></svg>,
  warn: <svg viewBox="0 0 24 24" width="14" height="14" {...P} strokeWidth={2.2}><path d="M12 4l9 16H3z" /><path d="M12 10v4" /><circle cx="12" cy="17" r=".8" fill="currentColor" /></svg>,
};

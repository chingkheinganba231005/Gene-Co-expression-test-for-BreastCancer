import React from "react";
import { createRoot } from "react-dom/client";
import App from "./App";
import { registerOffline, setupLayout } from "./platform";
import "./styles.css";

setupLayout("desktop");
createRoot(document.getElementById("root")!).render(<React.StrictMode><App layout="desktop" /></React.StrictMode>);
registerOffline();

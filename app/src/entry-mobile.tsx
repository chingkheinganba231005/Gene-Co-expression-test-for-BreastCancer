import React from "react";
import { createRoot } from "react-dom/client";
import App from "./App";
import { registerOffline, setupLayout } from "./platform";
import "./styles.css";

setupLayout("mobile");
createRoot(document.getElementById("root")!).render(<React.StrictMode><App layout="mobile" /></React.StrictMode>);
registerOffline();

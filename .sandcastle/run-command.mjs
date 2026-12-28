#!/usr/bin/env node
// Runs a shell command from inside the sandbox (as root) and prints its output.
import { execSync } from "node:child_process";

const args = process.argv.slice(2);
if (args.length === 0) {
    console.error("Usage: run-command.mjs <command...>");
    process.exit(1);
}

try {
    const result = execSync(args.join(" "), { stdio: "inherit" });
    process.exit(result === 0 ? 0 : result);
} catch (error) {
    process.exit(typeof error.status === "number" ? error.status : 1);
}
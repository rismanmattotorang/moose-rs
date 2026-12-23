// Starts the workbench. The token stands behind the # of the address, which a browser does not
// send to any server; it is taken out of the address and kept for this tab only.
import init, { run } from "./mrs_gui.js";

const start = document.getElementById("start");
const note = document.getElementById("note");
const given = new URLSearchParams(location.hash.slice(1).includes("=")
  ? location.hash.slice(1)
  : "token=" + location.hash.slice(1));
if (given.get("token")) {
  sessionStorage.setItem("moose-rs-token", given.get("token"));
  history.replaceState(null, "", location.pathname + location.search);
}
const token = sessionStorage.getItem("moose-rs-token");
if (!token) {
  note.textContent = "Open the address that moose-rs-web printed; the token is a part of it.";
} else {
  try {
    await init();
    start.remove();
    run(token, new URLSearchParams(location.search).get("file") ?? undefined);
  } catch (e) {
    note.textContent = "The workbench did not start: " + e;
    document.body.append(start); // it may be taken out already
  }
}

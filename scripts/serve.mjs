import { staticServer } from "./server.mjs";
const port = Number(process.env.PORT || 4173);
staticServer().listen(port, "127.0.0.1", () =>
  console.log("http://127.0.0.1:" + port + "/thermoFlow/"),
);

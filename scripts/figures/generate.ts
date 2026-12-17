// npm run figures: rewrite data/pcr-figure.json from the current engine
import { writeFileSync } from "node:fs";
import { dilutionFigure } from "./pcrDilution";

writeFileSync(
  "data/pcr-figure.json",
  JSON.stringify(dilutionFigure(), null, 1) + "\n",
);
console.log("wrote data/pcr-figure.json");

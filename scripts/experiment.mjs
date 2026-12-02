import { mkdir, writeFile } from "node:fs/promises";
import { SEALED_ROOM } from "../dist/packages/templates/src/index.js";
import { SealedSimulation } from "../dist/packages/simulation/src/index.js";
import { toKelvin, toCelsius } from "../dist/packages/domain/src/index.js";
const rows=[];
for(const exterior of [-30,0,5,20,50]){
  const sim=new SealedSimulation(SEALED_ROOM.dimensions,toKelvin(20),toKelvin(exterior));
  for(let hour=0;hour<=24;hour++){
    const s=sim.snapshot();
    if(s.energyErrorJ!==0 || s.temperatureK!==toKelvin(20)) throw new Error("Conservation regression");
    rows.push({exteriorC:exterior,elapsedS:s.elapsedS,interiorC:toCelsius(s.temperatureK),energyErrorJ:s.energyErrorJ});
    if(hour<24) sim.advance(3600);
  }
}
await mkdir("artifacts",{recursive:true});
await writeFile("artifacts/sealed-experiment.json",JSON.stringify({sha:process.env.GITHUB_SHA||"local",model:"sealed-analytic-0d",node:process.version,room:SEALED_ROOM,rows},null,2)+"\n");
await writeFile("artifacts/sealed-experiment.csv","exteriorC,elapsedS,interiorC,energyErrorJ\n"+rows.map(r=>Object.values(r).join(",")).join("\n")+"\n");
console.log(rows.length+" analytical samples: zero temperature drift and energy error.");

// Web Worker: runs the simulation off the main thread so typing never stalls.
import { runAll, type RunRequest, type RunResult } from "./run";

export interface WorkerMessage extends RunRequest {
  id: number;
}
export interface WorkerReply {
  id: number;
  result?: RunResult;
  error?: string;
}

self.onmessage = (e: MessageEvent<WorkerMessage>) => {
  const { id, ...req } = e.data;
  try {
    const result = runAll(req);
    (self as unknown as Worker).postMessage({
      id,
      result,
    } satisfies WorkerReply);
  } catch (err) {
    (self as unknown as Worker).postMessage({
      id,
      error: String(err),
    } satisfies WorkerReply);
  }
};

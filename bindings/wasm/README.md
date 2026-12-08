# Audio safety math: WebAssembly bindings

WebAssembly build of [audio-safety-math](https://github.com/chethandvg/audio-safety-math) for browsers and Node. Function names match the Rust crate. WebAssembly has its own maths library, so results that use exp, log or sin can differ from the native build in the last bit; CI checks every result against the shared golden vectors within their tolerances. Signals and lists of levels are `Float64Array`s (plain arrays work too); sample rates and channel counts must be whole numbers; dose arguments left `undefined` take the NIOSH rule (85 dBA, 3 dB exchange rate, 8 hours). The crate's constants (`NIOSH_CRITERION_DB`, `SURROUND_WEIGHT` and the others) are not exported here; they are available in Rust and Python.

```bash
npm install @chethandvg/audio-safety-math
```

In Node the package is ready as soon as it is loaded, with `require` or with `import`:

```js
const lib = require("@chethandvg/audio-safety-math");
console.log(lib.version()); // "0.1.1"
```

The `/web` build is for browsers. It is an ES module that fetches its `.wasm` file from beside itself, so wait for its default export once before calling anything. The bare name below needs a bundler or an import map; a page can also import the file by its path, `pkg/web/audio_safety_math_wasm.js`. A bundler that builds for browsers gets this build for the package's bare name too.

```js
import init, * as lib from "@chethandvg/audio-safety-math/web";

await init();
console.log(lib.version()); // "0.1.1"
```

If your bundler does not copy the `.wasm` file for you, import it by its path, `@chethandvg/audio-safety-math/pkg/web/audio_safety_math_wasm_bg.wasm`, and hand its address to the default export: `await init({ module_or_path: url })`.

Both builds come with TypeScript declarations.

## Building from source

These steps are for a clone of the repository, in `bindings/wasm`; the installed package holds only the two builds.

```bash
npm install
npm run build   # pkg/web for browsers, pkg/node for Node
npm test
```

Building needs Rust with the `wasm32-unknown-unknown` target and the `wasm-bindgen` CLI at the version pinned in `Cargo.toml`.

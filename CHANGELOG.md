# Changelog

## [1.3.0](https://github.com/pythonscad/pythonscad/compare/v1.2.0...v1.3.0) (2027-01-01)


### Features

* experimental feature "occt" to switch exact geometry on (default off) ([70649db](https://github.com/pythonscad/pythonscad/commit/70649dbd08cee7ab69dc86b2478bc8d1f18111eb))
* **export:** multipage svg pdf ([ac758ae](https://github.com/pythonscad/pythonscad/commit/ac758ae5c145a9c2aa333b83c2a36ec60e3004d3))
* **export:** unify PostScript export for 2D and 3D ([c14824c](https://github.com/pythonscad/pythonscad/commit/c14824c164d851fdc4c8a510eda6a3428b083b06))
* **fillet:** select fillet edges by mask midpoint (selmode) ([#1321](https://github.com/pythonscad/pythonscad/issues/1321)) ([dd21e48](https://github.com/pythonscad/pythonscad/commit/dd21e482f599905c6b3c08b5308bb4e2d3c4f4f2))
* **geometry:** add OCCT-backed BRepGeometry behind ENABLE_OCCT ([0d63ee0](https://github.com/pythonscad/pythonscad/commit/0d63ee052a656f37255dc8653076dbed6e584b88))
* **geometry:** create cube and cylinder as exact solids ([08df095](https://github.com/pythonscad/pythonscad/commit/08df0956ecd5994f8dc3db2752e8b5aec5577c15))
* **geometry:** create spheres as BRepGeometry when OCCT is enabled ([3786a28](https://github.com/pythonscad/pythonscad/commit/3786a28a78922b6306149388ca12d55e4659e5a1))
* **geometry:** exact linear_extrude and rotate_extrude ([0c7fc41](https://github.com/pythonscad/pythonscad/commit/0c7fc411adc9fc5c597811e1e6045c4a1f875090))
* **geometry:** exact polyhedron with planar faces ([1299960](https://github.com/pythonscad/pythonscad/commit/1299960d4009ccace64360721c328149607d6dd1))
* **geometry:** exact union, difference and intersection ([9e812b4](https://github.com/pythonscad/pythonscad/commit/9e812b4bd3d0e8e18fdda6a8183bf881255a3471))
* **geometry:** explicit fn keeps cylinder and circle faceted in exact geometry ([6dec3e1](https://github.com/pythonscad/pythonscad/commit/6dec3e1208861002af9deb68ef1026c412dae2d5))
* **gui:** list all export formats in File &gt; Export to format ([2a1703c](https://github.com/pythonscad/pythonscad/commit/2a1703cb7a2765036ba1368cc36bd572be0e1acd))
* **gui:** list all import formats in File &gt; Import ([891f151](https://github.com/pythonscad/pythonscad/commit/891f1514cd81edb01937e7aef550ce0f2e122bce))
* **gui:** play animate() in the Animate panel ([9533770](https://github.com/pythonscad/pythonscad/commit/953377070d824876c26250047c454ca2a2e36794))
* **ifrep:** accept any 3D solid, not only primitives ([1b3f516](https://github.com/pythonscad/pythonscad/commit/1b3f5167dc9ce4d0f61c32aac33c746a6a03147e))
* **ifrep:** add MeshSdf, exact signed distance for triangle meshes ([99a12d4](https://github.com/pythonscad/pythonscad/commit/99a12d4a0034af79607963ba7c1a7fafe59bc697))
* **io:** import STEP files through OpenCASCADE ([7c3de79](https://github.com/pythonscad/pythonscad/commit/7c3de79580cfc665843d625ec9215eb68b4b75e6))
* **io:** import STEP files through OpenCASCADE ([12c8536](https://github.com/pythonscad/pythonscad/commit/12c85362541347eb58e998c2f97e89acd516d4d4))
* **io:** report whether STEP export is exact or segmented ([98c779a](https://github.com/pythonscad/pythonscad/commit/98c779ad5bd910df2748cb0a1e80b95c3ad0cad4))
* **io:** write exact STEP for B-Rep geometry ([7fe0683](https://github.com/pythonscad/pythonscad/commit/7fe06836c241c2179552607f1be147c4ea1f0ab5))
* **mac:** own runner ([a503504](https://github.com/pythonscad/pythonscad/commit/a5035041bb5f92cbd4164df1f9073a0e817a2afd))
* **nurbs:** add kernel independent NURBS cage core ([368890f](https://github.com/pythonscad/pythonscad/commit/368890fc8f2b40fe8bbf6d8d44353d08f4775517))
* **nurbs:** add nurbs_patches() and nurbs_surface() ([b5b6ff9](https://github.com/pythonscad/pythonscad/commit/b5b6ff9fc680cdd43b2da51a0fee201dc272b9bd))
* **nurbs:** add nurbs_patches() and nurbs_surface() ([13acd68](https://github.com/pythonscad/pythonscad/commit/13acd68eb50d2f300fc1f47e4ab18186d3d48330))
* **nurbs:** exact STEP export of NURBS surfaces (OCCT) ([f122407](https://github.com/pythonscad/pythonscad/commit/f1224073c4eed3615e9b1960f5f38c8031264ab3))
* **nurbs:** merge regular regions into large B-spline surfaces for STEP ([4a0ac62](https://github.com/pythonscad/pythonscad/commit/4a0ac6289702477541e6f40ba59c16fabb2487b1))
* **nurbs:** NURBS for PythonSCAD: smooth polyhedra from control cages, expert access to the patches ([6e9b9b9](https://github.com/pythonscad/pythonscad/commit/6e9b9b930c230126c5866d85a808d16647ea3732))
* **occt:** Exact geometry and STEP via OpenCASCADE (experimental) ([55f51e7](https://github.com/pythonscad/pythonscad/commit/55f51e79fabab51b578751fa234275765d7d0f51))
* **occt:** keep exact booleans with the CGAL backend ([fd09239](https://github.com/pythonscad/pythonscad/commit/fd09239a9a29cd0d749815f6a3d67d9aedefaefa))
* **polyhedron:** add nurbs= control cage attributes ([7f86bc2](https://github.com/pythonscad/pythonscad/commit/7f86bc29fd10acf2cd0d3ee874716aeeb3c48554))
* **postscript:** plain postscript ([f548254](https://github.com/pythonscad/pythonscad/commit/f54825469b494c92ccfa5e87ccb1af7cd55bea62))
* **pyforge:** support customizer ([dc23540](https://github.com/pythonscad/pythonscad/commit/dc23540aefe04e65bbaf58c69e8e6620e78b0ee1))
* **python:** accept parameter values without a customizer panel ([cb874c7](https://github.com/pythonscad/pythonscad/commit/cb874c7b3a52fff135c4e7ea09bd5e2e239b4dd8))
* **python:** add animate() and keys() for simulations and games ([6b20fea](https://github.com/pythonscad/pythonscad/commit/6b20fea2f9580dc3e24eaec534fbe6ae917622cd))
* **python:** add animate() for frames which build on earlier ones ([959890b](https://github.com/pythonscad/pythonscad/commit/959890baf1ffbd4b23961728c8936b7e71325c85))
* **python:** add keys() to control an animation with the keyboard ([2e886c7](https://github.com/pythonscad/pythonscad/commit/2e886c7048825f9a9fb385d0f11f2f4f939aae1f))
* **python:** export a list as multi-page PDF or SVG ([99492f9](https://github.com/pythonscad/pythonscad/commit/99492f9750498347950e258a3a94fb78344981b2))
* **wasm:** export functions to list and set parameters ([153e6ee](https://github.com/pythonscad/pythonscad/commit/153e6eeeb6b912ce0c89e09fe04d8a6d4157fcf2))


### Bug Fixes

* **cgal:** don't bind a null CsgOpNode to a reference ([0ce44cc](https://github.com/pythonscad/pythonscad/commit/0ce44cc7fe7133bc38011373d4963fbffd041e0d))
* **chore:** Acquire GIL in sphere radius callback ([4194978](https://github.com/pythonscad/pythonscad/commit/41949786c6fe90a841eb31400ccd8bc3b5cbf160))
* **chore:** added MeshSdf.cc to setup.py ([4f1d0a3](https://github.com/pythonscad/pythonscad/commit/4f1d0a39098a7a23a55c2cf53cd68c8ea47c45b7))
* **chore:** allow ascii files to contain float rounding tolerances ([9d6f67d](https://github.com/pythonscad/pythonscad/commit/9d6f67da063b3c7680b58621cc9a96ab79e6fa5b))
* **chore:** always test with english locale ([b617658](https://github.com/pythonscad/pythonscad/commit/b6176580dbe9ece91aaab4fe4a4242a894fabf9f))
* **chore:** compiles again ([6a8a7b6](https://github.com/pythonscad/pythonscad/commit/6a8a7b6bdcd21cdc69203dd67ad779af6b4592e1))
* **chore:** corrected pre-commit ([5cec9c7](https://github.com/pythonscad/pythonscad/commit/5cec9c7f4324cc35656d7f54d555b1e28c72073c))
* **chore:** ctests ([4002c59](https://github.com/pythonscad/pythonscad/commit/4002c593f04d38a4871f8a5c2b92d7776d9857d0))
* **chore:** excluded all regression ([a73cc51](https://github.com/pythonscad/pythonscad/commit/a73cc51d8e22ff65424436797936328f11b86e60))
* **chore:** fix pip-liense stuff ([c1f47cf](https://github.com/pythonscad/pythonscad/commit/c1f47cf65ef9266a0764cfc91a6a3e7676cb28e2))
* **chore:** fix pre commit shell reidrection ([a3e0c61](https://github.com/pythonscad/pythonscad/commit/a3e0c61a89bcd6de578f3a8290b17db0098732d2))
* **chore:** fix precommit ([8dc88d8](https://github.com/pythonscad/pythonscad/commit/8dc88d8d4bcb11153d2ff1964d86ce65a9cad12b))
* **chore:** fix precommit ([39066b6](https://github.com/pythonscad/pythonscad/commit/39066b68b9148b44aa6ea9fa09d854d948003c7a))
* **chore:** fix precommit ([773527f](https://github.com/pythonscad/pythonscad/commit/773527f10f82dd98600b4a04c2a92661a3b621b9))
* **chore:** fixed ctests ([e9c6988](https://github.com/pythonscad/pythonscad/commit/e9c6988449127dec219659d822e54800084d4205))
* **chore:** fixed ctests after sync ([49421ea](https://github.com/pythonscad/pythonscad/commit/49421eabf98ac5e30ec09a2f1d7f4b0a5ac9863c))
* **chore:** fixed pre commit errors ([29c02af](https://github.com/pythonscad/pythonscad/commit/29c02af2494e2c5cb1d424d02253d9cdf9dc2ac4))
* **chore:** fixed pre-commit ([5f398db](https://github.com/pythonscad/pythonscad/commit/5f398db0133a51520a5466650878606eb3232b22))
* **chore:** fixed precommit ([73f5ae8](https://github.com/pythonscad/pythonscad/commit/73f5ae8d3c4168c5c240c7afe38084bdd279133e))
* **chore:** fixed renderer which got corrupted during sync ([eaaec39](https://github.com/pythonscad/pythonscad/commit/eaaec397ec6e38d00c81ae5a9540fc3de163a84b))
* **chore:** implement code review suggestions ([1a4656b](https://github.com/pythonscad/pythonscad/commit/1a4656b486cc5c9970c752fc3873e11513628e73))
* **chore:** implement some of the reviews ([973f1da](https://github.com/pythonscad/pythonscad/commit/973f1dad4283f66304deb2d403b633b3245513ce))
* **chore:** make sure ([100c2d9](https://github.com/pythonscad/pythonscad/commit/100c2d96b8116be126dc890abcbb6152bfc4a922))
* **chore:** make sure that files from the command line are actually loaded into the session ([983731d](https://github.com/pythonscad/pythonscad/commit/983731dd292649875ef2c3bf3f8babcef006cec9))
* **chore:** no double tests ([1aac4c2](https://github.com/pythonscad/pythonscad/commit/1aac4c24e26189f6dd1a58b4721e393e4e2dd742))
* **chore:** pre-commit ([5e039b7](https://github.com/pythonscad/pythonscad/commit/5e039b76afff57358c43ef20f00b5dacf0914db1))
* **chore:** pre-commit ([ccce2ab](https://github.com/pythonscad/pythonscad/commit/ccce2abb6ed940b0d33efbbeae4fbaf6b9f73b09))
* **chore:** pre-commit ([ac07bc4](https://github.com/pythonscad/pythonscad/commit/ac07bc4be18894740c7e322adef3bf81967205a1))
* **chore:** precommit fixes ([b91e423](https://github.com/pythonscad/pythonscad/commit/b91e42304ecaea1d87045b2c007eb1c4c95e3da1))
* **chore:** preformat check ([08479f9](https://github.com/pythonscad/pythonscad/commit/08479f99f37269e7243256c5bba3fd9dd1910b86))
* **chore:** removed unused Curve and Surface ([40623cf](https://github.com/pythonscad/pythonscad/commit/40623cfe66502bae39efb2aad2b23bb86cd34863))
* **chore:** repair 3md output ([77165ac](https://github.com/pythonscad/pythonscad/commit/77165acea93330632530e22a6b5c2effbcfc6cb2))
* **chore:** restore installation of openscad and pythonscad libs ([1700e7f](https://github.com/pythonscad/pythonscad/commit/1700e7f4805de20a6574a7d421f07f03912bb7e3))
* **chore:** revert changed github workflow ([0ba5c4f](https://github.com/pythonscad/pythonscad/commit/0ba5c4f57d50ee1b98366d5cdb1068379a6f74c1))
* **chore:** rotate extrude ([c5197d3](https://github.com/pythonscad/pythonscad/commit/c5197d395c184d9549486d85521deef82451f073))
* **chore:** udpated test result ([7439777](https://github.com/pythonscad/pythonscad/commit/743977709e814eeab5b7f5b032f9e372384ae2d0))
* **ci:** ignore upstream-sync tags when deriving the version ([94459d4](https://github.com/pythonscad/pythonscad/commit/94459d4f745ee72fcb98503acb39b8948054e70d))
* **ci:** ignore upstream-sync tags when deriving the version ([5275665](https://github.com/pythonscad/pythonscad/commit/5275665c9dda105dd5475e2325912d599d749fe7))
* **ci:** lock macOS Qt bootstrap requirements for Python &lt; 3.14 ([9ddb882](https://github.com/pythonscad/pythonscad/commit/9ddb8824022c47f7cc171e3049511cf5dcad472e))
* **cli:** apply parameter sets to Python designs ([e2669b7](https://github.com/pythonscad/pythonscad/commit/e2669b7bd092276732687e359dc73b03997724e0))
* drop merge leftovers that broke pythonscadlaser_lasercar ([ae89de0](https://github.com/pythonscad/pythonscad/commit/ae89de08bb0eaa72dce6bcff85a3bf82630e83ce))
* **frep:** include bounding box and res in cache key ([ce0cb49](https://github.com/pythonscad/pythonscad/commit/ce0cb491d491e78f7cd0669b058aefd4e1de525b))
* **gui:** crashes from session autosave on half-constructed and closed windows ([033f4db](https://github.com/pythonscad/pythonscad/commit/033f4db7cd16bdb89fa823a875247061bcae5e0f))
* **gui:** fix Color List lightness sorting direction and achromatic hue handling ([c08e6f4](https://github.com/pythonscad/pythonscad/commit/c08e6f4c396ff9cbd1e6036d245b52aed435bdbf))
* **gui:** generate valid code when importing files ([895ae49](https://github.com/pythonscad/pythonscad/commit/895ae49f71591b7a6b4fdeddc03fc2b9d126d908))
* **gui:** guard against MainWindow used before its TabManager exists ([14ea750](https://github.com/pythonscad/pythonscad/commit/14ea75022c005e939a9d49d2b12a92bd49395436))
* **gui:** unregister MainWindow from WindowManager on destruction ([765ccb8](https://github.com/pythonscad/pythonscad/commit/765ccb8e21a593b05b8ce36894b457ce80cc8e75))
* **ifrep:** include mesh hash in oracle name for frep cache key ([fea251d](https://github.com/pythonscad/pythonscad/commit/fea251d1b20120ee165b3cf407744d686ca742f0))
* **io:** describe exact STEP files as "PythonSCAD Model" ([546b89f](https://github.com/pythonscad/pythonscad/commit/546b89f85a71165836fe75c0f8f6149343b32423))
* **io:** verify exact STEP files and retry with split closed faces ([2ec175e](https://github.com/pythonscad/pythonscad/commit/2ec175e0d36299c90088002c6d8ccf0c0d4d7b45))
* **io:** write valid STEP REALs in the faceted STEP exporter ([0dcbd52](https://github.com/pythonscad/pythonscad/commit/0dcbd523a08047db347ba1b13713993593bcee0d))
* **manifold:** drop color-scheme lookup leftover from upstream merge ([397fde6](https://github.com/pythonscad/pythonscad/commit/397fde62dfe18dcea0427cf8f7d72311d444f910))
* **nurbs:** add sources to setup.py, finer auto level for semi-sharp creases ([c1519ae](https://github.com/pythonscad/pythonscad/commit/c1519ae488f4b54b016e944ee311cee34ea4aa15))
* **nurbs:** add sources to setup.py, finer auto level for semi-sharp creases ([120da67](https://github.com/pythonscad/pythonscad/commit/120da679a860a6848c86d2a3a5ed104cdd079c3d))
* **nurbs:** one corner value per vertex for all patch borders ([48cda85](https://github.com/pythonscad/pythonscad/commit/48cda856c6253220d0cf080f281bc0192f56ad20))
* **occt:** avoid the Windows crash when reading back split closed faces ([91daadd](https://github.com/pythonscad/pythonscad/commit/91daadda8123db3cd05b84245531d3901627900c))
* **occt:** fall back to the mesh for cavities on MinGW ([38dc6a4](https://github.com/pythonscad/pythonscad/commit/38dc6a43e89b53b5e38e36e91633bca91d12b0d1))
* **occt:** find nested polyhedron shells without OCCT's classifier ([250d08f](https://github.com/pythonscad/pythonscad/commit/250d08fc1709f8c948d773fe49a315a3922072ed))
* **occt:** give every STEP export its own temporary directory ([6c48997](https://github.com/pythonscad/pythonscad/commit/6c489974b17e5f96d8287f0ed431f65dc32613d4))
* **occt:** keep OpenCASCADE headers out of files that use printutils.h ([05290fb](https://github.com/pythonscad/pythonscad/commit/05290fb5474e995eb20c6a5c12a30e4644f11bf3))
* **occt:** keep the cavities of faceted polyhedra ([81b2218](https://github.com/pythonscad/pythonscad/commit/81b2218f9822b9261a204168b9516ac2ae81fbb0))
* **packaging:** ship the sources the sdist needs on every platform ([5db97dd](https://github.com/pythonscad/pythonscad/commit/5db97dd4d6e4df9e94ede6bf62fcf61c8160042e))
* **packaging:** ship the sources the sdist needs on every platform ([4ba0966](https://github.com/pythonscad/pythonscad/commit/4ba0966e0860039d9e8307c497bcc9f5db9199fd))
* **polyhedron:** orientation fix only for Python polyhedron() ([58b6e32](https://github.com/pythonscad/pythonscad/commit/58b6e321494887eb7ea76e67eeb6c771dc1b3b6b))
* **polyhedron:** turn a completely reversed closed polyhedron around ([35a931b](https://github.com/pythonscad/pythonscad/commit/35a931b08a54f944c028bf686f8d9a8a9fdd194d))
* preserve vertex precision in OFF and WRL exports ([#7334](https://github.com/pythonscad/pythonscad/issues/7334)) ([ec3a2e3](https://github.com/pythonscad/pythonscad/commit/ec3a2e3fa2156e076d5b5787a263ea34905c48ab))
* **python:** acquire GIL in extrude callbacks and harden twist/profile calls ([#1265](https://github.com/pythonscad/pythonscad/issues/1265)) ([f0809d8](https://github.com/pythonscad/pythonscad/commit/f0809d8e56d4458bca5936ba8e13bf97ec9a9237))
* **python:** detect the export() format for scripts without a directory ([35f0537](https://github.com/pythonscad/pythonscad/commit/35f0537e12b92e54b551fa0fe9241acb6addf389))
* **python:** judge sys.modules cleanup per top-level package on re-init ([#1291](https://github.com/pythonscad/pythonscad/issues/1291)) ([02b7dd9](https://github.com/pythonscad/pythonscad/commit/02b7dd95334a4f9dad996a7d4426e559f6202f7c))
* **python:** make rendervars() use the documented angles and position ([bf1f04a](https://github.com/pythonscad/pythonscad/commit/bf1f04a979250fbfc2add20b96790964074c1043))
* **python:** use-after-free when reading fn/fa/fs from a kwargs dict ([5b50e19](https://github.com/pythonscad/pythonscad/commit/5b50e19dff9c73f8b1f15c26b96f11426fd77e92))
* **rotate_extrude:** share vertices on the axis, don't create zero-area triangles ([c5cc6a8](https://github.com/pythonscad/pythonscad/commit/c5cc6a8d6d2def658d7b26732d95439555b13cb1))
* **windows:** install mingw32-make for the PyQt6 bindings build ([2fce5e0](https://github.com/pythonscad/pythonscad/commit/2fce5e0e793c5d7cbe1b9b885e87cf1078790e9b))


### Documentation

* add Pong as an example, make the collision example easier to read ([c320f61](https://github.com/pythonscad/pythonscad/commit/c320f61de8c7d2758d928b44ee8b72e84a20bd0d))
* describe animate() and add an example ([1ef2677](https://github.com/pythonscad/pythonscad/commit/1ef2677d0f633aae9000231c49a2808b0d16cffa))
* forward-port 1.2 maintenance changelog ([#1297](https://github.com/pythonscad/pythonscad/issues/1297)) ([0f8f8a3](https://github.com/pythonscad/pythonscad/commit/0f8f8a3a2911f6dc868185abd4e66af91bd59c6f))
* **frep:** clarify that res is cells per unit length ([70deaab](https://github.com/pythonscad/pythonscad/commit/70deaab006156be896ca8cc499ec6408d51644b5))
* limit the test-coverage requirement to product behavior changes ([3e23083](https://github.com/pythonscad/pythonscad/commit/3e23083fec1217f34ba33b8da4ccf6be6a66c307))
* limit the test-coverage requirement to product behavior changes ([368e972](https://github.com/pythonscad/pythonscad/commit/368e972604e1699be69bf1c21222b7081e6931fa))
* **nurbs:** homepage chapter NURBS Surfaces ([c80904d](https://github.com/pythonscad/pythonscad/commit/c80904d4f7ab4595cf54a838b2153827234ff154))
* **nurbs:** replace nurbs.py by four focused examples ([c603633](https://github.com/pythonscad/pythonscad/commit/c60363352620257b71f566bc8173e8f2e4953f36))
* **nurbs:** replace nurbs.py by four focused examples ([22afebf](https://github.com/pythonscad/pythonscad/commit/22afebfc71ed81003f6a878b79aebd61ba916425))
* **polyhedron:** document nurbs= and add example ([6ba8d33](https://github.com/pythonscad/pythonscad/commit/6ba8d3317a7865d39468fc3f7f642399ffc2289b))
* **polyhedron:** document nurbs= and add example ([447c393](https://github.com/pythonscad/pythonscad/commit/447c3935d39674663d76cb636c2c7f64ba22977c))
* **polyhedron:** faces are clockwise seen from outside ([d72039c](https://github.com/pythonscad/pythonscad/commit/d72039c9fe0131d4e5c57640cd723786a37350eb))
* **release:** add v1.2.2 release announcement ([#1290](https://github.com/pythonscad/pythonscad/issues/1290)) ([6bf365b](https://github.com/pythonscad/pythonscad/commit/6bf365b1ae0321c0f41c0e82fa2c03e789e3233d))
* **web:** document the exact geometry (OpenCASCADE) integration ([0961cdc](https://github.com/pythonscad/pythonscad/commit/0961cdcbc03edc9c4108e5a4bfd42c7b676dc495))

## [1.2.2](https://github.com/pythonscad/pythonscad/compare/v1.2.1...v1.2.2) (2026-11-28)


### Bug Fixes

* **python:** judge sys.modules cleanup per top-level package on re-init (backport to 1.2) ([#1293](https://github.com/pythonscad/pythonscad/issues/1293)) ([c40b65e](https://github.com/pythonscad/pythonscad/commit/c40b65e94bc8e2bd8879472e1ddb8cfab96b7232))
* **windows:** install mingw32-make for the PyQt6 bindings build ([#1294](https://github.com/pythonscad/pythonscad/issues/1294)) ([a27beca](https://github.com/pythonscad/pythonscad/commit/a27beca20d88d9ebd0d698265cbcd58e09b51338))


### Documentation

* **release:** announce v1.2.2 instead of v1.2.1 ([#1289](https://github.com/pythonscad/pythonscad/issues/1289)) ([457d4a8](https://github.com/pythonscad/pythonscad/commit/457d4a86ba433ea90de86020ec0a5b39b75ad50e))

## [1.2.1](https://github.com/pythonscad/pythonscad/compare/v1.2.0...v1.2.1) (2026-11-25)


### Bug Fixes

* **python:** acquire GIL in extrude callbacks and harden twist/profile calls ([#1265](https://github.com/pythonscad/pythonscad/issues/1265)) ([a4b9290](https://github.com/pythonscad/pythonscad/commit/a4b9290aea9d113cc80a09bcccac099e9ae2c2bb))


### Documentation

* **release:** add v1.2.1 release announcement ([#1275](https://github.com/pythonscad/pythonscad/issues/1275)) ([68a61e2](https://github.com/pythonscad/pythonscad/commit/68a61e247e98bcae74bf8fd6c4312a4b6fbb6b08)), closes [#1264](https://github.com/pythonscad/pythonscad/issues/1264)

## [1.2.0](https://github.com/pythonscad/pythonscad/compare/v1.1.2...v1.2.0) (2026-11-18)


### Features

* add patch(): boundary+holes surface builder (tube, panel, and ring-bridge modes) ([#1054](https://github.com/pythonscad/pythonscad/issues/1054)) ([f09a85a](https://github.com/pythonscad/pythonscad/commit/f09a85ad15f0df922afe9c7141dcaf61849226ae))
* **gui:** drag rotate, scale and translate along the real path ([d31a153](https://github.com/pythonscad/pythonscad/commit/d31a153ffeee688a3c8544a58435ebf6b17ad7e0))
* **gui:** drag sphere, cylinder, polyhedron and scalar cube size ([3fbb3c4](https://github.com/pythonscad/pythonscad/commit/3fbb3c4fe26f73ae38333b3547520ef735bf7a24))
* **gui:** drag supports marked() values, visible drag marker ([b50851d](https://github.com/pythonscad/pythonscad/commit/b50851dacdf4f4322a653fbf6528bbd723f4edf0))
* **gui:** GIMP-style Export and Export as ([#1042](https://github.com/pythonscad/pythonscad/issues/1042)) ([9f40c50](https://github.com/pythonscad/pythonscad/commit/9f40c509f429123bc21bf55fd69349819088d12f))
* **python:** add IDE shim package ([4515ab3](https://github.com/pythonscad/pythonscad/commit/4515ab3d765b7da80fea3a4c6811011bd4866873))
* **python:** deprecate nimport and document package-based libraries ([#1083](https://github.com/pythonscad/pythonscad/issues/1083)) ([2186a78](https://github.com/pythonscad/pythonscad/commit/2186a78405f72e8423d81c826f094025fb456c83))
* **python:** make MultiToolExporter prefix/suffix optional ([#1077](https://github.com/pythonscad/pythonscad/issues/1077)) ([c53e433](https://github.com/pythonscad/pythonscad/commit/c53e433ef36ea74be59734fe5618a8d619435cb3))
* **python:** remember the script line of each node for dragging ([8560911](https://github.com/pythonscad/pythonscad/commit/856091128a3a4102495578a8aa2ed612cf6b409f))
* **python:** render MultiToolExporter parts for F5 preview ([2069117](https://github.com/pythonscad/pythonscad/commit/2069117bbbe39560e6e607ecc3bef51efd208229))
* **web:** bring the production homepage onto master ([a3f795a](https://github.com/pythonscad/pythonscad/commit/a3f795a5772a9c1edb03d87b1dbdb19bcc2f2637))


### Bug Fixes

* **appimage:** build on Ubuntu 24.04 and test supported runtimes ([#1186](https://github.com/pythonscad/pythonscad/issues/1186)) ([d17aff0](https://github.com/pythonscad/pythonscad/commit/d17aff09227f32be5c6c04f2e1d1506dc7eb3bd9))
* **appimage:** preserve runtime staging and system libraries ([a1c68fb](https://github.com/pythonscad/pythonscad/commit/a1c68fb65394267c2fab25bd43e87551ec2a2161))
* **appimage:** stage PyQt6 on embedded Python search path ([f9aeeba](https://github.com/pythonscad/pythonscad/commit/f9aeeba481f48a420b520f428aa3f37863722216))
* **build:** install Qt6 only via macOS Homebrew ([#1111](https://github.com/pythonscad/pythonscad/issues/1111)) ([c75117e](https://github.com/pythonscad/pythonscad/commit/c75117e7823635cf818f1aa6da942d3287f4da1b))
* **build:** make macOS dependency build work on current macOS/SDK ([e9c5d19](https://github.com/pythonscad/pythonscad/commit/e9c5d192944ec499b90a9bc59e99b64684d02ad8))
* **build:** make macOS dependency build work on current macOS/SDK ([935b83b](https://github.com/pythonscad/pythonscad/commit/935b83b857475375289bcf10a1337dee5e6d17b7))
* **build:** refresh supported Linux distribution targets ([#1252](https://github.com/pythonscad/pythonscad/issues/1252)) ([7973627](https://github.com/pythonscad/pythonscad/commit/797362755ba614b460ef82d80b070005a5ce6b7e))
* **build:** support Nettle 3 and 4 digest APIs ([fe482c3](https://github.com/pythonscad/pythonscad/commit/fe482c342ea48bbe749563315741d0e58cdfd57f))
* **chore:** add proper step units ([a5ba42a](https://github.com/pythonscad/pythonscad/commit/a5ba42a3e1c56e1aa437b4215a69351bcbcdea9d))
* **chore:** add propert step units ([7871391](https://github.com/pythonscad/pythonscad/commit/787139124d3714ecb93fc9aefac1f66cc1505627))
* **chore:** added python stub for fragments ([599031f](https://github.com/pythonscad/pythonscad/commit/599031f2d7d3294f74e208268b049ccf60de26d1))
* **chore:** added test ([4b28b8f](https://github.com/pythonscad/pythonscad/commit/4b28b8fbbc894a1c4b310ecfbf8368de604237a8))
* **chore:** added version ([98a1416](https://github.com/pythonscad/pythonscad/commit/98a1416ffc34b3552b0913a3b19c379c980132fc))
* **chore:** applied patch ([d83317d](https://github.com/pythonscad/pythonscad/commit/d83317d00afaca22403624034c974d85e5cc43d2))
* **chore:** compiles ([9d064d1](https://github.com/pythonscad/pythonscad/commit/9d064d1c9c3b13b4d703d6d412c6ef949237c63c))
* **chore:** display git hash only once ([2f09537](https://github.com/pythonscad/pythonscad/commit/2f09537d40ec5c4a879e674c7db56b3f6cd0210e))
* **chore:** dont assert degenerated triangles ([dc38461](https://github.com/pythonscad/pythonscad/commit/dc3846178bd0dcd11b1a0549bc0ebbb2d25149f1))
* **chore:** dont assert degenerated triangles ([b0f64cf](https://github.com/pythonscad/pythonscad/commit/b0f64cff2ed9eecc162763b69e3b16f2ad886277))
* **chore:** dont use rand() ([d7202d3](https://github.com/pythonscad/pythonscad/commit/d7202d3d25444e6967f1c695dda3025444b9b51d))
* **chore:** dont use rand() ([9a8d651](https://github.com/pythonscad/pythonscad/commit/9a8d651ad4cab040410b283ac9c31080e381ff01))
* **chore:** enable polygon reduction ([9ce9305](https://github.com/pythonscad/pythonscad/commit/9ce9305d680eb3cbea992bd87de6c0d6713fe563))
* **chore:** exclude few files from precommit ([206e921](https://github.com/pythonscad/pythonscad/commit/206e921d650c97421ac26b95e3840348cd0e41d4))
* **chore:** fix ([a2e786f](https://github.com/pythonscad/pythonscad/commit/a2e786fd226db62955ed91b7a7319b3ad853067f))
* **chore:** fixed ([3ae6c65](https://github.com/pythonscad/pythonscad/commit/3ae6c654560e0a472f9d6f2def2072f0a02f3238))
* **chore:** fixed ([677db54](https://github.com/pythonscad/pythonscad/commit/677db544558e052a7a0ddc6bde4b2586ad507e14))
* **chore:** fixed ctests ([93e8985](https://github.com/pythonscad/pythonscad/commit/93e898533397e5c01a93f3b4b5646a4bf244e825))
* **chore:** fixed pre-commit ([eaceaaa](https://github.com/pythonscad/pythonscad/commit/eaceaaabfcd226ac0107b3809e33dbaaf126f1c5))
* **chore:** fixed pre-commit errors ([c09bcbf](https://github.com/pythonscad/pythonscad/commit/c09bcbf72933b873ed77c43e3e4319510fd63bd1))
* **chore:** fixed precommit ([419a2a4](https://github.com/pythonscad/pythonscad/commit/419a2a4c80f95e57abe3ff574b115490dd47338f))
* **chore:** fixed precommit syntax ([f8f5f0f](https://github.com/pythonscad/pythonscad/commit/f8f5f0f4d4acae225555917c2474be2471ba8a7c))
* **chore:** fixed typo in pyi file ([292cf99](https://github.com/pythonscad/pythonscad/commit/292cf990ac049e395566025a43f8285af808bf91))
* **chore:** get it compile again ([8e25f9e](https://github.com/pythonscad/pythonscad/commit/8e25f9e8e8d4348bc88a06873565848ff019ea16))
* **chore:** homepage ([b790df4](https://github.com/pythonscad/pythonscad/commit/b790df451314cb7b3f104f54106966aaccabe187))
* **chore:** homepage fixes ([9d877ed](https://github.com/pythonscad/pythonscad/commit/9d877edf89e0a8e6a5ef9594244c69c9b05bc826))
* **chore:** improved ([b760e32](https://github.com/pythonscad/pythonscad/commit/b760e32752d09821a542cb92e39906e0961aedc7))
* **chore:** imrpoved layout ([a42343f](https://github.com/pythonscad/pythonscad/commit/a42343f67f83fc215105193952fd88b3769bcdea))
* **chore:** last fixes ([30aee9b](https://github.com/pythonscad/pythonscad/commit/30aee9b1c81e766c045a0340608626066ce247da))
* **chore:** make wrap more stable ([7131e13](https://github.com/pythonscad/pythonscad/commit/7131e134e589b5afc4b951a1139ff313bbfdabac))
* **chore:** remove ([c7539b9](https://github.com/pythonscad/pythonscad/commit/c7539b9a24b45ab2680f4109962e4d49b6c052a5))
* **chore:** remove trailing line ([ab5f8c4](https://github.com/pythonscad/pythonscad/commit/ab5f8c45e8677c95fa0e4b894212acf7c1a4efef))
* **chore:** removed old code ([3e8c386](https://github.com/pythonscad/pythonscad/commit/3e8c386204771b793f630a836667864667112d92))
* **chore:** sanitized ([2a299d3](https://github.com/pythonscad/pythonscad/commit/2a299d35fd83b9b7aa331fe5a179a3fbff8e610d))
* **chore:** some more cleanup ([88630aa](https://github.com/pythonscad/pythonscad/commit/88630aa11929f8c798eccaf106e38fd9703b57c9))
* **chore:** some script fixes ([a65eab6](https://github.com/pythonscad/pythonscad/commit/a65eab696df448a80d6caba092e67c9b08f86c25))
* **chore:** udpated homepage ([6605c7a](https://github.com/pythonscad/pythonscad/commit/6605c7a777259f0c59259a8aa731e9d31bdab0dd))
* **chore:** unformat ([fb60efa](https://github.com/pythonscad/pythonscad/commit/fb60efadbb1ad3c4d35a5cc6d82b934db71ae5bf))
* **chore:** using both algorithms ([3c489f5](https://github.com/pythonscad/pythonscad/commit/3c489f502a9b76fa094e7a645c98fd3f6658a940))
* **chore:** using older version ([#1085](https://github.com/pythonscad/pythonscad/issues/1085)) ([3c33ceb](https://github.com/pythonscad/pythonscad/commit/3c33ceb09ab6479898ac9dd40ad8c477d6200952))
* **ci:** compare manifold releases by commit SHA ([#1110](https://github.com/pythonscad/pythonscad/issues/1110)) ([6cae11a](https://github.com/pythonscad/pythonscad/commit/6cae11adfdd64bce812c105027f9e518ae6d9ab6))
* **ci:** keep Homebrew from upgrading pinned qtbase to 6.12 ([#1134](https://github.com/pythonscad/pythonscad/issues/1134)) ([d7f2a67](https://github.com/pythonscad/pythonscad/commit/d7f2a67991fc52ff3cd4c04a2cc07e817f83e3bf))
* **deps:** update dependency three to v0.186.0 ([a00e716](https://github.com/pythonscad/pythonscad/commit/a00e716d6c09f114e52eefc7d34b403db5e0643a))
* **deps:** update dependency three to v0.186.1 ([#1075](https://github.com/pythonscad/pythonscad/issues/1075)) ([1b1ef90](https://github.com/pythonscad/pythonscad/commit/1b1ef909c70ded9d6ed9edf1a33be50a988833ca))
* **examples:** replace output with show in website example scripts as output is deprecated ([#1209](https://github.com/pythonscad/pythonscad/issues/1209)) ([255d649](https://github.com/pythonscad/pythonscad/commit/255d6490b5d6baaff119a7fbf6a56793a52bcd93))
* **export:** brand EXPORT_CREATOR as PythonSCAD ([#1074](https://github.com/pythonscad/pythonscad/issues/1074)) ([a0553c1](https://github.com/pythonscad/pythonscad/commit/a0553c15dfe68008c6d10ef99e55b64452f2888f))
* **export:** fall back to defaultColor for invalid POV face colors ([#1072](https://github.com/pythonscad/pythonscad/issues/1072)) ([31db26d](https://github.com/pythonscad/pythonscad/commit/31db26d721f997d981828e6542e4b3183adf2b51))
* **geometry:** fillet 2D union/difference seams with r= ([#1069](https://github.com/pythonscad/pythonscad/issues/1069)) ([6f30eb7](https://github.com/pythonscad/pythonscad/commit/6f30eb769fcd140a482f320752217fb5ad9da07c))
* **geometry:** keep wrap() from dropping slices of wrapped solids ([74eac4a](https://github.com/pythonscad/pythonscad/commit/74eac4a7f536cfb1646746e89071a93a8af8ec2c))
* **geometry:** keep wrap() from dropping slices of wrapped solids ([93785c4](https://github.com/pythonscad/pythonscad/commit/93785c40f100d997c31d228d4d161697539a511f)), closes [#1005](https://github.com/pythonscad/pythonscad/issues/1005)
* **geometry:** preserve pulled cavities during final rendering ([#1201](https://github.com/pythonscad/pythonscad/issues/1201)) ([7411cbc](https://github.com/pythonscad/pythonscad/commit/7411cbcb273ada2d6b738355db702cf1ded8f795))
* **geometry:** stop pull() dropping faces on axis-aligned cuts ([#1131](https://github.com/pythonscad/pythonscad/issues/1131)) ([85aae00](https://github.com/pythonscad/pythonscad/commit/85aae0084a37ecf220ca349dbe080535f3064150))
* **geometry:** use a valid wrapSlice comparator and wrap outline indices ([f3af558](https://github.com/pythonscad/pythonscad/commit/f3af5588a731073e86412a47f8aa1ba7b0fa47eb))
* **glview:** pass hInstance to CreateWindowExA for OffscreenContextWGL ([#1145](https://github.com/pythonscad/pythonscad/issues/1145)) ([40fcdbd](https://github.com/pythonscad/pythonscad/commit/40fcdbdb43bcdc135c97f0e0c48cd952e0efc35f))
* **gui:** cancel rendering before closing source tabs ([#1196](https://github.com/pythonscad/pythonscad/issues/1196)) ([b7183b0](https://github.com/pythonscad/pythonscad/commit/b7183b05d3e0ccc7a586dfa8cd3e68fb5246f164))
* **gui:** handle Custom in parameterShapeSignature switch ([#1140](https://github.com/pythonscad/pythonscad/issues/1140)) ([065deee](https://github.com/pythonscad/pythonscad/commit/065deeec94ea637ccec90933ba9d3e8854df5aa8)), closes [#1139](https://github.com/pythonscad/pythonscad/issues/1139)
* **gui:** keep drag marker visible while dragging ([9d03da4](https://github.com/pythonscad/pythonscad/commit/9d03da4a1b1246fa7af433969d903aa3cfa5029c))
* **gui:** load .pythonscadrc from the PythonSCAD config directory ([3bfefaa](https://github.com/pythonscad/pythonscad/commit/3bfefaa20d65eee75bf40bc0e314f1013f5fbc8d))
* **gui:** preserve icon theme on OS theme changes ([#1144](https://github.com/pythonscad/pythonscad/issues/1144)) ([5a0e728](https://github.com/pythonscad/pythonscad/commit/5a0e728bbe86444916c5dc0bf95676adc33daf16))
* **gui:** preserve window-wide search state across tabs ([#1199](https://github.com/pythonscad/pythonscad/issues/1199)) ([cf5a420](https://github.com/pythonscad/pythonscad/commit/cf5a420a0f0f2422dee8f4747b6cb6ba22e28b8e))
* **gui:** reload companion customizer JSON on disk change ([90077cf](https://github.com/pythonscad/pythonscad/commit/90077cfe702ef819a1b0d6549dedb07d8fd5a858))
* **gui:** smoother interactive point dragging ([d9f1442](https://github.com/pythonscad/pythonscad/commit/d9f14429ce7f11e4abd2c9d0c60bfffb3e0306c3))
* **i18n:** complete missing translations and refresh catalogs ([#1250](https://github.com/pythonscad/pythonscad/issues/1250)) ([1fdce87](https://github.com/pythonscad/pythonscad/commit/1fdce87abcc11247dc4a6450fa3098177b7f60e4))
* **io:** skip degenerate triangles in 3MF export ([#1163](https://github.com/pythonscad/pythonscad/issues/1163)) ([693381d](https://github.com/pythonscad/pythonscad/commit/693381d2c344d94aec4bdf40eb2883ddbade0fe1))
* **locale:** regenerate catalogs and translate new UI strings for Release 1.2 ([#1078](https://github.com/pythonscad/pythonscad/issues/1078)) ([eb0b570](https://github.com/pythonscad/pythonscad/commit/eb0b5701e5294198ab8a036f28c36b5d81788ba7))
* **macos:** build releases for macOS 15 ([#1184](https://github.com/pythonscad/pythonscad/issues/1184)) ([051775e](https://github.com/pythonscad/pythonscad/commit/051775e02ae69f085699b8b412a6197164a28b83))
* **pypi:** ship real lib3mf in manylinux wheels ([#1064](https://github.com/pythonscad/pythonscad/issues/1064)) ([5678aa9](https://github.com/pythonscad/pythonscad/commit/5678aa917f9b36e1624856c0f35243aa5d4fcf12))
* **python:** allow patch(displacement=None) ([#1146](https://github.com/pythonscad/pythonscad/issues/1146)) ([77a9412](https://github.com/pythonscad/pythonscad/commit/77a94125c80e2b289cf33e06ca1e1f17f728c7b2))
* **python:** avoid --repl SIGBUS on ctypes via sys.stdin REPL ([#1148](https://github.com/pythonscad/pythonscad/issues/1148)) ([3364987](https://github.com/pythonscad/pythonscad/commit/33649873088ba058df614bff3cb759615cd1509c))
* **python:** bootstrap pip from PyPI when ensurepip is missing ([#1215](https://github.com/pythonscad/pythonscad/issues/1215)) ([4d3fb0e](https://github.com/pythonscad/pythonscad/commit/4d3fb0e13fe9fb3f75a1096e0fb7cb1dc982b6d6))
* **python:** build with Python 3.10 (Ubuntu 22.04) ([649288a](https://github.com/pythonscad/pythonscad/commit/649288a3b216287cf70a99072a52774607f4e8e9))
* **python:** create venv in a subprocess instead of the GUI process ([#1215](https://github.com/pythonscad/pythonscad/issues/1215)) ([a5cda51](https://github.com/pythonscad/pythonscad/commit/a5cda519a2784a9da109a432933b1fe27d10891c))
* **python:** find distro modules when no python binary is bundled ([#1174](https://github.com/pythonscad/pythonscad/issues/1174)) ([b93791d](https://github.com/pythonscad/pythonscad/commit/b93791dda993b823f7c2644af272e497143846d8))
* **python:** make 2D position/size vectors work like 3D ([#1162](https://github.com/pythonscad/pythonscad/issues/1162)) ([c675d62](https://github.com/pythonscad/pythonscad/commit/c675d62302fbf9a5f48b23afd502a060d87f53c0))
* **python:** probe ensurepip in the venv interpreter, not the creator ([#1215](https://github.com/pythonscad/pythonscad/issues/1215)) ([171ad05](https://github.com/pythonscad/pythonscad/commit/171ad0539f76b5ebe7e45116b8fbb501a7b3b511))
* **python:** register _openscad in pythonscad-python runner ([#1063](https://github.com/pythonscad/pythonscad/issues/1063)) ([ef192bf](https://github.com/pythonscad/pythonscad/commit/ef192bf067d167f1cc86faa80afc23aa2dc6e058))
* **python:** resolve Windows venv Scripts/ directory ([#1068](https://github.com/pythonscad/pythonscad/issues/1068)) ([6418e8d](https://github.com/pythonscad/pythonscad/commit/6418e8dbf923682c489994039b2b2f53e65edb19))
* **python:** run bootstrap pip as a module to pass Windows self-update guard ([#1215](https://github.com/pythonscad/pythonscad/issues/1215)) ([1259a13](https://github.com/pythonscad/pythonscad/commit/1259a13d2a0979485c86ddece81a594287bfdd49))
* **python:** show output of failing venv helper subprocess ([#1215](https://github.com/pythonscad/pythonscad/issues/1215)) ([71d0084](https://github.com/pythonscad/pythonscad/commit/71d00848e57bc03468a4730a09ef9b0dbc65d569))
* **python:** sync _openscad stubs with v1.2 API surface ([424e67e](https://github.com/pythonscad/pythonscad/commit/424e67e97bf66be4684eb9bfe9f6643d77fe5542))
* register .scad default and .py Open With associations ([#1154](https://github.com/pythonscad/pythonscad/issues/1154)) ([f1caa51](https://github.com/pythonscad/pythonscad/commit/f1caa517f6847f9454a3979b06bd0c5451d20852))
* **render:** apply theme colors consistently and refresh cached renderers ([#1217](https://github.com/pythonscad/pythonscad/issues/1217)) ([c5c6416](https://github.com/pythonscad/pythonscad/commit/c5c64165e80f6256a66c2579f2bd8bd25a630fca))
* **smoke:** make packaged release tests reliable on clean runners ([#1189](https://github.com/pythonscad/pythonscad/issues/1189)) ([8099061](https://github.com/pythonscad/pythonscad/commit/809906166925c8351f26fb53605ec174a67cc908))
* **smoke:** pin release artifacts to the tested source commit ([#1193](https://github.com/pythonscad/pythonscad/issues/1193)) ([cd90bc1](https://github.com/pythonscad/pythonscad/commit/cd90bc1f4205a6529d18445c3453a68f84c90baf))
* **smoke:** repair Windows run lookup and fresh-build completion ([#1187](https://github.com/pythonscad/pythonscad/issues/1187)) ([b54fb5e](https://github.com/pythonscad/pythonscad/commit/b54fb5e20628a8ba425eafb32414bffa50248fed))
* **test:** stop macos repl-smoke SIGBUS from ctypes import ([#1135](https://github.com/pythonscad/pythonscad/issues/1135)) ([43a1231](https://github.com/pythonscad/pythonscad/commit/43a1231b1b1b4ec810ac653066c09bd187f2a312))
* **web:** show the site navigation on the production homepage ([5e81f57](https://github.com/pythonscad/pythonscad/commit/5e81f570f9a07f0a6e782767e9061d8bb4ac3a32))
* **workflow:** Add extra semver check. ([3987e86](https://github.com/pythonscad/pythonscad/commit/3987e86e100598888249dc91fbba55c8b26cdb1b))
* **workflow:** Check latest release against the quiet time. ([d1a1b64](https://github.com/pythonscad/pythonscad/commit/d1a1b643fe0f8ed3b80b5fad1f7f3fefbb14ccd2))
* **workflow:** Fix comparison. ([057f381](https://github.com/pythonscad/pythonscad/commit/057f381f6797b28ba609910fd83ab47833bc1cdd))
* **workflow:** Handle case when no release is found in previous step. ([f694931](https://github.com/pythonscad/pythonscad/commit/f69493141ac22c6bb9ca368a8f23b06003fcf0b6))
* **workflow:** Make sure to use the commit from the local repo. ([20bffd1](https://github.com/pythonscad/pythonscad/commit/20bffd11ed089aea36f0d28e07ac78a8f6c5fb76))
* **workflow:** Update PR and commit messages. ([41a0a34](https://github.com/pythonscad/pythonscad/commit/41a0a34a65322bb0472bc5d913282da096fcdf7b))


### Documentation

* adopt AGENTS.md and document test/milestone conventions ([#1071](https://github.com/pythonscad/pythonscad/issues/1071)) ([9bd49ae](https://github.com/pythonscad/pythonscad/commit/9bd49ae020d6f458ea4045138180942bebd175f1))
* clarify osimport/osuse/osinclude/nimport roles ([#1076](https://github.com/pythonscad/pythonscad/issues/1076)) ([1e12319](https://github.com/pythonscad/pythonscad/commit/1e123190c0c9248d099a489cfe242001c86ec763))
* document polygon per-vertex corner radius ([#1082](https://github.com/pythonscad/pythonscad/issues/1082)) ([44217dc](https://github.com/pythonscad/pythonscad/commit/44217dc9f08de9f478987279b165bc9ffbb0b1b8))
* drop duplicate broken patch() cheatsheet link ([#1109](https://github.com/pythonscad/pythonscad/issues/1109)) ([bdd37e7](https://github.com/pythonscad/pythonscad/commit/bdd37e76bd27ccb81a945ef6043e8af0a452332c)), closes [#1108](https://github.com/pythonscad/pythonscad/issues/1108)
* fill v1.2 API reference gaps for new behaviour ([bd265b9](https://github.com/pythonscad/pythonscad/commit/bd265b937c3369fcf82a16d375388ae58d474ab0))
* link v1.2.0 release notes and add slicer integration guide ([#1256](https://github.com/pythonscad/pythonscad/issues/1256)) ([4e49328](https://github.com/pythonscad/pythonscad/commit/4e493282d767109fd839edf66ec3264ce04a9d86))
* **release:** add release announcement for PythonSCAD v1.2.0 "Quadratum" ([57333c8](https://github.com/pythonscad/pythonscad/commit/57333c8b922c101f995b5ba98c4f3ca7b4855e47))
* **wrap:** drop the experimental-flag caveat for 2D targets ([1bdb68e](https://github.com/pythonscad/pythonscad/commit/1bdb68e03988ba3b657ff855ef4d5fa1998b9d31))
* **wrap:** drop wrap-polygon from the man page and API help ([2ecc388](https://github.com/pythonscad/pythonscad/commit/2ecc3884a1b75474a93947e0961715f0a692c292))

## [1.1.2](https://github.com/pythonscad/pythonscad/compare/v1.1.1...v1.1.2) (2026-07-16)


### Bug Fixes

* **deps:** update actions/cache action to v6 ([#890](https://github.com/pythonscad/pythonscad/issues/890)) ([a4c5f6b](https://github.com/pythonscad/pythonscad/commit/a4c5f6be75a7443a0751b60b455838a80ce43761))


### Documentation

* **release:** add release notes for PythonSCAD v1.1.2 "Prominentio" ([#895](https://github.com/pythonscad/pythonscad/issues/895)) ([aef28e2](https://github.com/pythonscad/pythonscad/commit/aef28e2290016e41c503a5f3b07e764c8d1127f7))

## [1.1.1](https://github.com/pythonscad/pythonscad/compare/v1.1.0...v1.1.1) (2026-07-15)


### Bug Fixes

* **ci:** correct Renovate vcpkg file matcher ([3e9b2c8](https://github.com/pythonscad/pythonscad/commit/3e9b2c82b0610f49493be7d6084107a4cf95b3ea))
* **ci:** harden vcpkg baseline updater ([1f6ab02](https://github.com/pythonscad/pythonscad/commit/1f6ab02eafd29e1f1bc1231607bfc45a59745ec5))
* **core:** correct foldable boundary comment typo ([0f326a7](https://github.com/pythonscad/pythonscad/commit/0f326a7d81e51202cf77ff50667a22e149f7ec3a))
* **core:** declare isatty for non-MSVC lexer builds ([712690d](https://github.com/pythonscad/pythonscad/commit/712690d61b5ba4da0af4af1e28b603a985647d0a))
* **gui:** restore/establish  Python custom menu items functionality ([b5c2b08](https://github.com/pythonscad/pythonscad/commit/b5c2b085435dc47834f00de3b1125a75ae120521))
* **pypi:** address wheel build review feedback ([d00c939](https://github.com/pythonscad/pythonscad/commit/d00c9398c0f77d5e21fe62b35118b96e3e16ba5a))
* **pypi:** address wheel review feedback ([9cf3a33](https://github.com/pythonscad/pythonscad/commit/9cf3a3371fbcfd3ed98095af931e6fdcd28b8f56))
* **pypi:** align macOS wheel deployment target ([1e96f43](https://github.com/pythonscad/pythonscad/commit/1e96f43a21708f9fd13c3be708ee427cc8e97165))
* **pypi:** apply Copilot wheel cleanup feedback ([821ef24](https://github.com/pythonscad/pythonscad/commit/821ef24b48054eecd488978ccaa7fa0657233f13))
* **pypi:** avoid empty PATH entries in wheel setup ([a1a7fb5](https://github.com/pythonscad/pythonscad/commit/a1a7fb578fe26bd3d35bdfbf79691f0c41671151))
* **pypi:** build lib3mf from source on macOS ([c06bb26](https://github.com/pythonscad/pythonscad/commit/c06bb2678000d10b47a6614cbc521de12bc6abe0))
* **pypi:** build lib3mf in manylinux wheels ([fcbedd9](https://github.com/pythonscad/pythonscad/commit/fcbedd9e256294d4e12485ebff426a5e44473bea))
* **pypi:** clarify wheel build diagnostics ([7f8ebb4](https://github.com/pythonscad/pythonscad/commit/7f8ebb4eaf105409d400b83d7eb55cb943c0f892))
* **pypi:** clean up wheel debug and macOS repair ([d3e49ba](https://github.com/pythonscad/pythonscad/commit/d3e49baaccd5a2da933b7ca58650b5eb563c720d))
* **pypi:** clean wheel build configuration ([8b86584](https://github.com/pythonscad/pythonscad/commit/8b865841c4a18deeb6d93764eea5996ada10c9b7))
* **pypi:** disable MSVC whole-program optimization ([6f4c175](https://github.com/pythonscad/pythonscad/commit/6f4c175bcd1e7263107e9e621902257821becd39))
* **pypi:** drop unused Boost.System link dependency ([10fb84f](https://github.com/pythonscad/pythonscad/commit/10fb84fdfd3cac684e56e618b154a37239b0561a))
* **pypi:** guard macOS lib3mf dylib copy ([9555dea](https://github.com/pythonscad/pythonscad/commit/9555dea0b4bf5e1e8a12b7a81a88c036c33871cf))
* **pypi:** harden lib3mf source downloads ([a61fbe7](https://github.com/pythonscad/pythonscad/commit/a61fbe705127d331ad41f7bf0fc157d71cc2cae1))
* **pypi:** install manylinux compiler before lib3mf fallback ([1860454](https://github.com/pythonscad/pythonscad/commit/1860454205a09912d52ca0b66fc1cc113210005a))
* **pypi:** install manylinux lib3mf fallback into system libdir ([b73765e](https://github.com/pythonscad/pythonscad/commit/b73765e6f7a529a464346400e459f8b3aecdfaa7))
* **pypi:** keep C++ flags off macOS C sources ([1be2642](https://github.com/pythonscad/pythonscad/commit/1be2642db6de2a1e7791602b1ebd0468432b9a40))
* **pypi:** keep Windows vcpkg checkout complete ([6b518f6](https://github.com/pythonscad/pythonscad/commit/6b518f62dd0bb166e28b9c396197bde48d03296b))
* **pypi:** preserve Windows vcpkg cache compatibility ([4450d2c](https://github.com/pythonscad/pythonscad/commit/4450d2c608c0e531405435fe412f0cc49fce5b9c))
* **pypi:** purge corrupt boost-regex binary cache ([e0cd5b3](https://github.com/pythonscad/pythonscad/commit/e0cd5b356503baf9af7ccc9e21f7111d5ff4276f))
* **pypi:** rebuild stale Windows vcpkg install tree ([c66eb05](https://github.com/pythonscad/pythonscad/commit/c66eb0587c0281346897110ade9cca6e4e2b9745))
* **pypi:** remove temporary wheel diagnostics ([b759291](https://github.com/pythonscad/pythonscad/commit/b75929165123c365f2501cd24afbfcbc34b52a81))
* **pypi:** repair incomplete boost-regex vcpkg cache ([cb154bd](https://github.com/pythonscad/pythonscad/commit/cb154bd68b843afb728a5098995d61c7381a8a8d))
* **pypi:** repair macOS and Boost wheel linking ([4d471d4](https://github.com/pythonscad/pythonscad/commit/4d471d414e3a74d372f8dec418a007824cf692b4))
* **pypi:** resolve lib-prefixed Boost regex import libs ([7de8ad8](https://github.com/pythonscad/pythonscad/commit/7de8ad875888f185b96ae3f8fed2580c58ab789f))
* **pypi:** resolve platform wheel link paths ([974539a](https://github.com/pythonscad/pythonscad/commit/974539a4d4d88d9c68f1a6d31f9bf971cb2d2b5b))
* **pypi:** restore PyPI wheel builds ([cd3383d](https://github.com/pythonscad/pythonscad/commit/cd3383d6440ee7a4fdcad200ab3a5f34a7fea20a))
* **pypi:** restore wheel build workflow ([440f520](https://github.com/pythonscad/pythonscad/commit/440f520affe66e4aefeb42d57c8568c1c012d6f8))
* **pypi:** restore Windows vcpkg PATH reliably ([7268d73](https://github.com/pythonscad/pythonscad/commit/7268d735560f95571c74156bfc2e1e92533ee73d))
* **pypi:** support macOS Objective-C sources ([49fe425](https://github.com/pythonscad/pythonscad/commit/49fe425c5da2075ba0018b74f07e9ce6feaf60ee))
* **pypi:** tidy wheel release diagnostics ([92d3ce8](https://github.com/pythonscad/pythonscad/commit/92d3ce81c014d6be96940a982fca0d70aab04188))
* **pypi:** treat Windows Boost regex as header-only ([5f822aa](https://github.com/pythonscad/pythonscad/commit/5f822aa2fce06571df41b165682ce0f5f5bc4a56))
* **pypi:** validate Windows vcpkg baseline pin ([b7f7bd7](https://github.com/pythonscad/pythonscad/commit/b7f7bd715aa8700eac2db85cec0fb3ae9024f24c))
* **python:** preserve compiler feature version in REPL ([b693d37](https://github.com/pythonscad/pythonscad/commit/b693d375ee4b3b5d8f52a190ea8186e9a1d0670f))
* **python:** use default compiler flags for fallback REPL ([f62e3bb](https://github.com/pythonscad/pythonscad/commit/f62e3bbb893dc30a57b2129177e871553c6eb66d))
* **windows:** declare isatty for MinGW lexer builds ([c728598](https://github.com/pythonscad/pythonscad/commit/c728598f05ef56418d318ff9d897fe4ba793f8c7))
* **windows:** make sources build with MSVC wheels ([d6699ba](https://github.com/pythonscad/pythonscad/commit/d6699ba164a8e6891d41a79023238c0a3f618453))


### Documentation

* reflect auto CI cancellation and auto Copilot re-review ([5f46a0f](https://github.com/pythonscad/pythonscad/commit/5f46a0f322e844a1b6ea9533bb3dfcb19d8a6d42))

## [1.1.0](https://github.com/pythonscad/pythonscad/compare/v1.0.0...v1.1.0) (2026-07-11)


### Features

* **appdata:** replace inherited OpenSCAD releases with PythonSCAD history ([#796](https://github.com/pythonscad/pythonscad/issues/796)) ([ca27d4e](https://github.com/pythonscad/pythonscad/commit/ca27d4ef452b277872c2dcfb3680ec3b661da554))
* **gui:** add form-based bug report template and Help menu action ([#751](https://github.com/pythonscad/pythonscad/issues/751)) ([2dd38b8](https://github.com/pythonscad/pythonscad/commit/2dd38b873d98e40e3103bbcaa7d6b964eadc0db0))
* **gui:** AIDock preferences ([#6836](https://github.com/pythonscad/pythonscad/issues/6836)) ([9aed34f](https://github.com/pythonscad/pythonscad/commit/9aed34f1cbc49585d006c25be04e7ad07162792b))
* **mesh:** add ability for mesh to output color ([01b2d6b](https://github.com/pythonscad/pythonscad/commit/01b2d6b51f0c86ccd9fc0b8b8307cf7b07205809))
* **packaging:** bundle IPython 9.x with MSYS2 psutil vendoring ([#746](https://github.com/pythonscad/pythonscad/issues/746)) ([8c10144](https://github.com/pythonscad/pythonscad/commit/8c1014491069184283c33c48078dad4b9df4e239))
* **pip:** add binary wheels for PyPI distribution ([#744](https://github.com/pythonscad/pythonscad/issues/744)) ([a0b9b5f](https://github.com/pythonscad/pythonscad/commit/a0b9b5f2335c7a9e61ea7dbc8aa5bad41b67120b))
* **python:** add rounded_cube helper with r or d rounding ([#738](https://github.com/pythonscad/pythonscad/issues/738)) ([1d38779](https://github.com/pythonscad/pythonscad/commit/1d387794f559f73f3c8ef57c58e4e3d40b9922a5))
* **python:** support single-file multitool 3MF export ([#831](https://github.com/pythonscad/pythonscad/issues/831)) ([141d8b6](https://github.com/pythonscad/pythonscad/commit/141d8b64496d5faf3dc84485a1b9673a6fb72d84))
* **release:** add automated release smoke tooling ([#870](https://github.com/pythonscad/pythonscad/issues/870)) ([040f4c2](https://github.com/pythonscad/pythonscad/commit/040f4c20089877aef47fe5fe721dd6199df863c5))
* **release:** add release-announcement for v0.16.0 ([2e92fe4](https://github.com/pythonscad/pythonscad/commit/2e92fe4e207866d3dc9856aca36de3e19f693d7b))
* **release:** add release-announcement for v0.17.0 ([a2fcab4](https://github.com/pythonscad/pythonscad/commit/a2fcab48365da7f35ad3493d8e90f9854d281e21))
* **release:** add release-announcement for v0.18.0 ([dbc7c96](https://github.com/pythonscad/pythonscad/commit/dbc7c969037ca02a1d6d751c1545a3de452f4f30))
* **release:** add release-announcement for v0.20.0 ([809e21c](https://github.com/pythonscad/pythonscad/commit/809e21c9e33b7dcf97bf398a5c64bbf848682049))
* **release:** add release-announcement for v1.1.0 ([b6e645c](https://github.com/pythonscad/pythonscad/commit/b6e645ca4b6a4b213852b6ca0352f8dd75ec4094))
* **release:** rename release announcement for v1.0. to have proper "v" prefix ([5c6dd68](https://github.com/pythonscad/pythonscad/commit/5c6dd68f2a756efa721614b70db5a2159eec5abe))
* **wasm:** add CPython 3.14 WebAssembly browser support ([#697](https://github.com/pythonscad/pythonscad/issues/697)) ([6920f8f](https://github.com/pythonscad/pythonscad/commit/6920f8fcde8500497fc05dfd81dfa5441ee32d68))
* **wasm:** in-browser playground with notebook UI and website integration ([#800](https://github.com/pythonscad/pythonscad/issues/800)) ([46658ad](https://github.com/pythonscad/pythonscad/commit/46658ad022588084925fe8e4f4fc0e659062fc78))


### Bug Fixes

* **appimage:** bundle GMP runtime library ([#858](https://github.com/pythonscad/pythonscad/issues/858)) ([4e5df24](https://github.com/pythonscad/pythonscad/commit/4e5df240a2fb6533831c9f1f8a6770bbec285ac3))
* **appimage:** disable GTK platform theme for Qt6 ([#857](https://github.com/pythonscad/pythonscad/issues/857)) ([6444058](https://github.com/pythonscad/pythonscad/commit/644405891090a2c6e01de114c1a6e3ca4485d402))
* **appimage:** isolate GIO modules from host runtime ([#856](https://github.com/pythonscad/pythonscad/issues/856)) ([29fc4f3](https://github.com/pythonscad/pythonscad/commit/29fc4f3af3c79f3a0975909231650fd72f5bac54))
* **assert:** issue warning instead of hard assert ([#810](https://github.com/pythonscad/pythonscad/issues/810)) ([f056785](https://github.com/pythonscad/pythonscad/commit/f0567859f4d6ea48274435ee7beb67395693c363))
* **build:** add OpenSSL package build dependencies ([#846](https://github.com/pythonscad/pythonscad/issues/846)) ([ed77c6f](https://github.com/pythonscad/pythonscad/commit/ed77c6fb3316aa8b0d1b8a6d30e4a99bc9f8d351)), closes [#845](https://github.com/pythonscad/pythonscad/issues/845)
* **building:** enable USE_QT6 option in building documentation ([#833](https://github.com/pythonscad/pythonscad/issues/833)) ([409a2bd](https://github.com/pythonscad/pythonscad/commit/409a2bd4ac99a6931897e80e642e0dfad0f54b72))
* **build:** restore configure_file writability check with clearer diagnostics ([#756](https://github.com/pythonscad/pythonscad/issues/756)) ([7d2cbf7](https://github.com/pythonscad/pythonscad/commit/7d2cbf732ca197d71c97b285ee5dd626e43fc6cb))
* **chore:** add missed FrepNode ([#865](https://github.com/pythonscad/pythonscad/issues/865)) ([f3e0c0d](https://github.com/pythonscad/pythonscad/commit/f3e0c0d991418d066d345b1350180ec05b7ea09e))
* **chore:** compiles again ([f39bd7e](https://github.com/pythonscad/pythonscad/commit/f39bd7e87db77d75a4c9d3b1a58dc637dcf8421d))
* **chore:** customizer delevers recent values ([#720](https://github.com/pythonscad/pythonscad/issues/720)) ([8d8e09f](https://github.com/pythonscad/pythonscad/commit/8d8e09f8295849b23f416b7a93ed5d05d72693af))
* **chore:** fixed meaning of stroke parameter ([980f545](https://github.com/pythonscad/pythonscad/commit/980f545e68f1917739e4990f0d58cd2684aebd70))
* **chore:** get negation correct ([ed8b7a2](https://github.com/pythonscad/pythonscad/commit/ed8b7a2bfc044b40311f593737d4b336f3d97d66))
* **chore:** merge ([a35eea8](https://github.com/pythonscad/pythonscad/commit/a35eea847b9a088dadd3c3b43bf57387746fd67d))
* **chore:** merge it ([035ee5d](https://github.com/pythonscad/pythonscad/commit/035ee5d2001a20339892b3146e9620c991f98ebf))
* **chore:** merging ([adeef5c](https://github.com/pythonscad/pythonscad/commit/adeef5c55125070895592b848d57e431a7a6f499))
* **chore:** removed comment ([321c518](https://github.com/pythonscad/pythonscad/commit/321c51835a1d56a35b8cbccd4e58b8ddede06bd7))
* **ci:** exempt Dependabot commits from commitlint body rule ([#762](https://github.com/pythonscad/pythonscad/issues/762)) ([5184596](https://github.com/pythonscad/pythonscad/commit/5184596208e0400773a2154859cdfe291ed19e58)), closes [#757](https://github.com/pythonscad/pythonscad/issues/757) [#758](https://github.com/pythonscad/pythonscad/issues/758)
* **ci:** guard release-please PR output ([#838](https://github.com/pythonscad/pythonscad/issues/838)) ([d237eee](https://github.com/pythonscad/pythonscad/commit/d237eee0744fb14c7cf780df9eb1ebeddb6be36c))
* **ci:** install OpenSSL dev package for Debian builds ([#848](https://github.com/pythonscad/pythonscad/issues/848)) ([a89d0fb](https://github.com/pythonscad/pythonscad/commit/a89d0fb1443904f0dd05cd5ffc6a1ec4a554259f)), closes [#847](https://github.com/pythonscad/pythonscad/issues/847)
* **ci:** install pip-licenses before bundle step on Windows and macOS ([#792](https://github.com/pythonscad/pythonscad/issues/792)) ([ea74ade](https://github.com/pythonscad/pythonscad/commit/ea74aded9575828d7f6347f208de66e212af1d9e))
* **ci:** resolve zizmor 1.26 high-severity workflow findings ([#787](https://github.com/pythonscad/pythonscad/issues/787)) ([43ed78c](https://github.com/pythonscad/pythonscad/commit/43ed78cadcd395fd720c43df65e4f1a7fa8ff152))
* **ci:** restore clang-tidy cache speed after cancel-in-progress rollout ([#786](https://github.com/pythonscad/pythonscad/issues/786)) ([dabd672](https://github.com/pythonscad/pythonscad/commit/dabd672f4c1df477808e3adc68d203cc9e9978ca))
* **ci:** sign bundled Python native extensions for macOS notarization ([#775](https://github.com/pythonscad/pythonscad/issues/775)) ([c963d95](https://github.com/pythonscad/pythonscad/commit/c963d95616f26af6362aee3f78d87feb404d05e3))
* **ci:** trust openscad Homebrew tap before installing dependencies ([#732](https://github.com/pythonscad/pythonscad/issues/732)) ([40345f3](https://github.com/pythonscad/pythonscad/commit/40345f34b35209ec170cc7906850a07df02a92b1))
* clean implementation with correct formatting ([7173204](https://github.com/pythonscad/pythonscad/commit/71732048141374775fbb794d078ac6142f9b5914))
* clean up compiler warnings in openscad_gui and Tree.h ([#765](https://github.com/pythonscad/pythonscad/issues/765)) ([85573f2](https://github.com/pythonscad/pythonscad/commit/85573f2c4657671786cd558257f15aa2180bc1c3))
* **customizer:** defer text field preview until commit ([#830](https://github.com/pythonscad/pythonscad/issues/830)) ([e4e91d2](https://github.com/pythonscad/pythonscad/commit/e4e91d205db4d576a6f41fb72d13281b2afab280))
* **deps:** update dependency three to v0.185.1 ([#826](https://github.com/pythonscad/pythonscad/issues/826)) ([1d827bd](https://github.com/pythonscad/pythonscad/commit/1d827bd30dd463c9a38642874254ba5357082ce7))
* **gui:** align desktop file ID with installed .desktop entry ([#739](https://github.com/pythonscad/pythonscad/issues/739)) ([a82c63b](https://github.com/pythonscad/pythonscad/commit/a82c63b0cdb2bacaab1ffef19737f616a280ed90))
* **gui:** launch gvim reliably as external editor ([#806](https://github.com/pythonscad/pythonscad/issues/806)) ([2caf6ff](https://github.com/pythonscad/pythonscad/commit/2caf6ffb779cc7738d8010eb21a34a91e9c30e94))
* **locale:** regenerate POT/PO files for v1.1.0 ([#876](https://github.com/pythonscad/pythonscad/issues/876)) ([661475d](https://github.com/pythonscad/pythonscad/commit/661475d6e5a5501430de856cd66c004e657e4709))
* **python:** accept 1-3 element vectors in resize() ([#749](https://github.com/pythonscad/pythonscad/issues/749)) ([026fe94](https://github.com/pythonscad/pythonscad/commit/026fe949a601de00b9e378298bd1e3da2e1c58cb))
* **python:** detect pythonscad-python argv[0] to enter Python mode ([#794](https://github.com/pythonscad/pythonscad/issues/794)) ([84c54d7](https://github.com/pythonscad/pythonscad/commit/84c54d71593a6bae754ce9971d95ffff8ab07bfc))
* **python:** make nimport() work on Windows and report errors ([#729](https://github.com/pythonscad/pythonscad/issues/729)) ([8aab5d1](https://github.com/pythonscad/pythonscad/commit/8aab5d1bc83918dbfce6143ae5d17736ed5953c2))
* **python:** preserve venv base executable ([#873](https://github.com/pythonscad/pythonscad/issues/873)) ([889f5d2](https://github.com/pythonscad/pythonscad/commit/889f5d26436cbaba3e326cd67596d5a51f7013b7))
* **python:** prevent segfault when cloning nodes for children() ([#785](https://github.com/pythonscad/pythonscad/issues/785)) ([a7bf067](https://github.com/pythonscad/pythonscad/commit/a7bf067dd1dca678192063a8e3d2ebd2f3b3286a))
* **python:** refresh script import path on reinit ([#843](https://github.com/pythonscad/pythonscad/issues/843)) ([eda3d76](https://github.com/pythonscad/pythonscad/commit/eda3d768d122425925addb95ac8dfc9d101e2177))
* **python:** use semantic version helpers ([#835](https://github.com/pythonscad/pythonscad/issues/835)) ([2d7f9e9](https://github.com/pythonscad/pythonscad/commit/2d7f9e945ac12f66b9df0671a6f35204678974b9))
* **release:** keep Linux package smoke artifacts bind-mountable ([#875](https://github.com/pythonscad/pythonscad/issues/875)) ([522df82](https://github.com/pythonscad/pythonscad/commit/522df827bdd3fbd5134cedf24a9885b91144bca6))
* **release:** smoke test local Windows artifacts ([#872](https://github.com/pythonscad/pythonscad/issues/872)) ([63039e0](https://github.com/pythonscad/pythonscad/commit/63039e09645e3e8474627882affdb5780781ce04))
* report unsafe fillet topology ([#809](https://github.com/pythonscad/pythonscad/issues/809)) ([4e79fe4](https://github.com/pythonscad/pythonscad/commit/4e79fe419b369c89f0a70044ed093a133ff17220))
* use Cmd instead of Ctrl in hyperlink tooltip on macOS ([4936618](https://github.com/pythonscad/pythonscad/commit/49366181fb428d8b7085738702542b293c5bd812))
* use Cmd instead of Ctrl in tooltip on macOS ([5ab9d3b](https://github.com/pythonscad/pythonscad/commit/5ab9d3bec239c46f298008217a208dd156426e6d)), closes [#4725](https://github.com/pythonscad/pythonscad/issues/4725)
* use Cmd instead of Ctrl in tooltip on macOS ([a474df6](https://github.com/pythonscad/pythonscad/commit/a474df698a00af87c28dc53015dacc1a52c80fec)), closes [#4725](https://github.com/pythonscad/pythonscad/issues/4725)
* use existing labels in issue templates ([#808](https://github.com/pythonscad/pythonscad/issues/808)) ([b2ca812](https://github.com/pythonscad/pythonscad/commit/b2ca812ff71b5b03da0bd62089437062942467c5))
* **wasm:** compile svg target with -fPIC for web build ([#798](https://github.com/pythonscad/pythonscad/issues/798)) ([7c0aaec](https://github.com/pythonscad/pythonscad/commit/7c0aaecbd61d7c18070340608559522474881fb3))
* **wasm:** Emscripten 6.0 sysroot and Python 3.14 browser builds ([#777](https://github.com/pythonscad/pythonscad/issues/777)) ([17a0403](https://github.com/pythonscad/pythonscad/commit/17a0403f3e00800e1ac63c85661d00c89e380774))
* **windows:** add packaged Python runtime search paths ([#864](https://github.com/pythonscad/pythonscad/issues/864)) ([2ba937d](https://github.com/pythonscad/pythonscad/commit/2ba937dbdebc243741423be49f6e95ab2f450e6d))
* **windows:** initialize embedded Python sysconfig state ([#866](https://github.com/pythonscad/pythonscad/issues/866)) ([bfde23d](https://github.com/pythonscad/pythonscad/commit/bfde23d03b960104580bc29283613b7c72a74c92))
* **windows:** patch libpython import lib on the fly and silence CMP0207 ([#764](https://github.com/pythonscad/pythonscad/issues/764)) ([0c9e2ca](https://github.com/pythonscad/pythonscad/commit/0c9e2cab0a1c89e8a6dc24e592ded6144a969645))
* **windows:** resolve Python stdlib path and executable for --repl ([#851](https://github.com/pythonscad/pythonscad/issues/851)) ([56dd11e](https://github.com/pythonscad/pythonscad/commit/56dd11eb67ef1fccd45f1aa6bd5c28291d8755f1))
* **windows:** suppress false-positive "Uninstall failed" on upgrade ([#860](https://github.com/pythonscad/pythonscad/issues/860)) ([19853e4](https://github.com/pythonscad/pythonscad/commit/19853e4c4de679402604fd28083434436b483aa4))


### Documentation

* **python:** document single-file multitool 3MF export ([#832](https://github.com/pythonscad/pythonscad/issues/832)) ([7c3ec8d](https://github.com/pythonscad/pythonscad/commit/7c3ec8da795423b9c4ab78b9a3490614a15e8216))
* **release:** address review feedback ([ad1623c](https://github.com/pythonscad/pythonscad/commit/ad1623c931613a0e0faa584d4a7c3be4956dfc19))
* revamp homepage and download UX (closes [#741](https://github.com/pythonscad/pythonscad/issues/741)) ([#752](https://github.com/pythonscad/pythonscad/issues/752)) ([f8cc3c0](https://github.com/pythonscad/pythonscad/commit/f8cc3c03df0dbe4bac6a431e668f32bf83af3f9c))

## [1.0.0](https://github.com/pythonscad/pythonscad/compare/v0.20.0...v1.0.0) (2026-06-02)


### ⚠ BREAKING CHANGES

* **python:** "from openscad import *" now resolves to the pure-Python overlay added in the next commit, not to this C extension directly. Python code that imported the C extension by its old name must switch to "import _openscad".

### Features

* **chore:** add pythonscad logo source ([#710](https://github.com/pythonscad/pythonscad/issues/710)) ([bd017d2](https://github.com/pythonscad/pythonscad/commit/bd017d25e3d965856592f042c969c3df6a966ec3))
* **ci:** add MSIX packaging as reusable composite action ([#638](https://github.com/pythonscad/pythonscad/issues/638)) ([422b28a](https://github.com/pythonscad/pythonscad/commit/422b28a15f9070e547df1696a3b434584f096521))
* **distributions:** add support for Fedora 44 and Ubuntu 26.04 LTS ([#624](https://github.com/pythonscad/pythonscad/issues/624)) ([5a78c77](https://github.com/pythonscad/pythonscad/commit/5a78c77f73d0f662884c312ddd41f2d670b23a4c))
* **gui:** display absolute filepath in the title bar ([#576](https://github.com/pythonscad/pythonscad/issues/576)) ([41c6552](https://github.com/pythonscad/pythonscad/commit/41c6552d2a658a7be824864623a7f4e3a23d1a6a))
* **gui:** replace Python trust dialog with inline trust bar ([#667](https://github.com/pythonscad/pythonscad/issues/667)) ([1382dd7](https://github.com/pythonscad/pythonscad/commit/1382dd7515c91cc18593e0b5f1ca5281a90ba1e0))
* **install:** per-user Windows installer with on-demand UAC elevation ([#696](https://github.com/pythonscad/pythonscad/issues/696)) ([20a4f18](https://github.com/pythonscad/pythonscad/commit/20a4f186df15c53e939385522c05bb2faf453291))
* native vector operations for addition, subtraction, scaling, dot and cross product ([#588](https://github.com/pythonscad/pythonscad/issues/588)) ([267c753](https://github.com/pythonscad/pythonscad/commit/267c7535f6daccbf76a3499c8442738983d7ae71))
* **polyline:** polylines work with difference and intersection now ([#572](https://github.com/pythonscad/pythonscad/issues/572)) ([6f0ee76](https://github.com/pythonscad/pythonscad/commit/6f0ee76f29ca90151cfecea36b1dcd9306bbc51a))
* **python:** add MultiToolExporter helper to pythonscad module ([#585](https://github.com/pythonscad/pythonscad/issues/585)) ([e15e0cf](https://github.com/pythonscad/pythonscad/commit/e15e0cfd5542572c9fef52720e5b04d602d718db))
* **python:** expose root ColorNode RGBA as solid property `c` ([#562](https://github.com/pythonscad/pythonscad/issues/562)) ([0da296a](https://github.com/pythonscad/pythonscad/commit/0da296abcae4d4762226de22c95e66d7e15ee2c8))
* **python:** introduce _openscad / openscad / pythonscad three-module layout ([#579](https://github.com/pythonscad/pythonscad/issues/579)) ([542c89e](https://github.com/pythonscad/pythonscad/commit/542c89eaac1e9bdcac3115e3a9f1370076be1234))
* **python:** launch real IPython via --ipython, add --repl for legacy prompt ([#600](https://github.com/pythonscad/pythonscad/issues/600)) ([96d8fa5](https://github.com/pythonscad/pythonscad/commit/96d8fa5b1736be5411b16a74bffaa3251ef014ad))
* **release:** Windows code signing via Certum SimplySign (local script) ([#703](https://github.com/pythonscad/pythonscad/issues/703)) ([838a916](https://github.com/pythonscad/pythonscad/commit/838a9165658bec62bb059de4f2bb0a4e2f65908a))


### Bug Fixes

* **3mf:** scope per-mesh material IDs to append_polyset (lib3mf v1) ([#592](https://github.com/pythonscad/pythonscad/issues/592)) ([823a572](https://github.com/pythonscad/pythonscad/commit/823a572abc12e29e5f8bf72d1e487e32f30f9067)), closes [#591](https://github.com/pythonscad/pythonscad/issues/591)
* **appstream:** align &lt;id&gt; and desktop filename to reverse-DNS convention ([#684](https://github.com/pythonscad/pythonscad/issues/684)) ([f9b3cf1](https://github.com/pythonscad/pythonscad/commit/f9b3cf1e0f0050588f3226f0e903cc859fd43375))
* **build:** add hidapi and libspnav dependencies across all platforms ([#700](https://github.com/pythonscad/pythonscad/issues/700)) ([6a202a9](https://github.com/pythonscad/pythonscad/commit/6a202a98644e6cd0bdb2749f800b23455e374a1e))
* **build:** guard sha256_digest call for nettle 4.0 API change ([#630](https://github.com/pythonscad/pythonscad/issues/630)) ([6695570](https://github.com/pythonscad/pythonscad/commit/66955702f8bbc13967acb8b8bb1a8a180004a6f4)), closes [#629](https://github.com/pythonscad/pythonscad/issues/629)
* **chore:** accept defines on command line also during animation ([#699](https://github.com/pythonscad/pythonscad/issues/699)) ([78bb534](https://github.com/pythonscad/pythonscad/commit/78bb534abf2982a114e3db5e963f79fe08bc11c2))
* **chore:** improved GUI performance ([be2c045](https://github.com/pythonscad/pythonscad/commit/be2c045b3e63f46b323f640fdfbd17bcd0a96ba5))
* **chore:** make it compilable ([#605](https://github.com/pythonscad/pythonscad/issues/605)) ([0534499](https://github.com/pythonscad/pythonscad/commit/0534499aa0de6d0e4774da2a564cdb1b1d9571fa))
* **chore:** rebrand remaining OpenSCAD references to PythonSCAD ([#676](https://github.com/pythonscad/pythonscad/issues/676)) ([1514bcf](https://github.com/pythonscad/pythonscad/commit/1514bcf167699e6bdeedc08ed2683248ff872eff))
* **chore:** replace more openscad links ([#672](https://github.com/pythonscad/pythonscad/issues/672)) ([c276831](https://github.com/pythonscad/pythonscad/commit/c2768315e29b1316527b37e24189e3fb5289ad33))
* **chore:** update Homepage URL ([#669](https://github.com/pythonscad/pythonscad/issues/669)) ([63288f2](https://github.com/pythonscad/pythonscad/commit/63288f2044a98a63759199e5fc81d36bc637a849))
* **ci:** bind-mount output dir in arm64 Docker builds for deb and rpm ([#639](https://github.com/pythonscad/pythonscad/issues/639)) ([86eafc4](https://github.com/pythonscad/pythonscad/commit/86eafc483640968628fcce6054f18125ef6822cf)), closes [#615](https://github.com/pythonscad/pythonscad/issues/615)
* **ci:** digest-pin all container images in supported-distributions.json ([#663](https://github.com/pythonscad/pythonscad/issues/663)) ([#664](https://github.com/pythonscad/pythonscad/issues/664)) ([8722c7b](https://github.com/pythonscad/pythonscad/commit/8722c7b226bc6b3894d7910dc3a9f75070bda30e))
* **ci:** harden workflows — permissions, template-injection, shellcheck, hash-pin ([#613](https://github.com/pythonscad/pythonscad/issues/613)) ([#662](https://github.com/pythonscad/pythonscad/issues/662)) ([3021bdc](https://github.com/pythonscad/pythonscad/commit/3021bdc6d809ec601b369b0ba007683b48e5990a))
* **ci:** use CERTUM_CERTIFICATE_CN secret for MSIX publisher DN ([#704](https://github.com/pythonscad/pythonscad/issues/704)) ([f4c3d15](https://github.com/pythonscad/pythonscad/commit/f4c3d15ac96c323dca56ce93790300582f36ad75))
* **ci:** use PAT when promoting release so PyPI workflow gets triggered ([#582](https://github.com/pythonscad/pythonscad/issues/582)) ([05c1508](https://github.com/pythonscad/pythonscad/commit/05c1508a67bd29d4746a57a0a6e44e5d838bf291))
* **csg:** handle missing CONCAT case in CSGTreeEvaluator switch ([#653](https://github.com/pythonscad/pythonscad/issues/653)) ([2814b29](https://github.com/pythonscad/pythonscad/commit/2814b2901527081947b698a909c1a25545de3ba9))
* **debug:** updated pythonscad logo on mac ([#655](https://github.com/pythonscad/pythonscad/issues/655)) ([4954ff0](https://github.com/pythonscad/pythonscad/commit/4954ff0b554932fd1c0857410a6d805f46be4660))
* **docs:** proof of project ownership for certum.pl to get proper Windows SmartScreen certificates ([#692](https://github.com/pythonscad/pythonscad/issues/692)) ([e9142c0](https://github.com/pythonscad/pythonscad/commit/e9142c0817ec4816628884eaf2f0fb1f90c00a8d))
* **gui:** defer editorContentChanged signal until activeEditor is set ([#694](https://github.com/pythonscad/pythonscad/issues/694)) ([0331363](https://github.com/pythonscad/pythonscad/commit/03313630b0bf8bcea942b800298fd16e35169373)), closes [#690](https://github.com/pythonscad/pythonscad/issues/690)
* **gui:** don't mark windows as quitting on session-manager checkpoint ([#581](https://github.com/pythonscad/pythonscad/issues/581)) ([7da0c96](https://github.com/pythonscad/pythonscad/commit/7da0c967265a2433ed3f014dc9329ad8970b8668)), closes [#580](https://github.com/pythonscad/pythonscad/issues/580)
* **gui:** fix startup crash and double file dialog from welcome screen ([#695](https://github.com/pythonscad/pythonscad/issues/695)) ([46619c3](https://github.com/pythonscad/pythonscad/commit/46619c32ff27c028f3bf3feef56f339eb049fb6f))
* **gui:** improve color contrast for Python branding text in dark mode ([#641](https://github.com/pythonscad/pythonscad/issues/641)) ([d42ec18](https://github.com/pythonscad/pythonscad/commit/d42ec18a29a8d32ea88fde3e7b1dbe22aa73176d))
* **gui:** offer exit or discard when session file is too new ([#708](https://github.com/pythonscad/pythonscad/issues/708)) ([285e3ab](https://github.com/pythonscad/pythonscad/commit/285e3ab3461793ea856abbad3c8efb64324ddf76))
* **gui:** persist per-window geometry in session restore ([#627](https://github.com/pythonscad/pythonscad/issues/627)) ([7de0ca9](https://github.com/pythonscad/pythonscad/commit/7de0ca9f69039ffdd8b7985166b6087a40704b96))
* **gui:** remove automatic parameter refresh timer ([#654](https://github.com/pythonscad/pythonscad/issues/654)) ([d78ff0f](https://github.com/pythonscad/pythonscad/commit/d78ff0f8880dc45ae55f98f87904b029ba564940))
* **gui:** restore New button in welcome dialog when Python is disabled ([#637](https://github.com/pythonscad/pythonscad/issues/637)) ([62b3e61](https://github.com/pythonscad/pythonscad/commit/62b3e613550de3907b0cf53200fd8bbf900da692)), closes [#616](https://github.com/pythonscad/pythonscad/issues/616)
* **gui:** route all compile/parse output to console widget ([#643](https://github.com/pythonscad/pythonscad/issues/643)) ([00664ee](https://github.com/pythonscad/pythonscad/commit/00664eeaf438fbf7fe7814e5fb6cce7e255c0142))
* **gui:** shorten IPC socket name to fit macOS sun_path limit ([#640](https://github.com/pythonscad/pythonscad/issues/640)) ([f48b4f1](https://github.com/pythonscad/pythonscad/commit/f48b4f1a359b04a203f780b1ef8fbe5ad59556df)), closes [#623](https://github.com/pythonscad/pythonscad/issues/623)
* **html:** update AboutDialog text for PythonSCAD ([#661](https://github.com/pythonscad/pythonscad/issues/661)) ([35490b0](https://github.com/pythonscad/pythonscad/commit/35490b04c8d27a56bba0ea3e36498509fff33616))
* improve error handling and string comparisons (closes [#648](https://github.com/pythonscad/pythonscad/issues/648)) ([#652](https://github.com/pythonscad/pythonscad/issues/652)) ([10c0ae6](https://github.com/pythonscad/pythonscad/commit/10c0ae633db17820fdf7bc8b1948e62b058fa3bc))
* **install:** align AppStream metainfo filename with &lt;id&gt; suffix ([#693](https://github.com/pythonscad/pythonscad/issues/693)) ([91bde99](https://github.com/pythonscad/pythonscad/commit/91bde999e28f070de9bebfad45abf23094c19812)), closes [#685](https://github.com/pythonscad/pythonscad/issues/685)
* **io,python:** fix import/export deprecation message and raise file errors ([#656](https://github.com/pythonscad/pythonscad/issues/656)) ([555ff92](https://github.com/pythonscad/pythonscad/commit/555ff92054e7d57f7eccb61b610617b3a41a5c50))
* **laser:** improved link function ([ecaa0dc](https://github.com/pythonscad/pythonscad/commit/ecaa0dcb636c73c5cce353a41705da7376529056))
* **locale:** regenerate POT/PO files to fix stale OpenSCAD branding msgid ([#686](https://github.com/pythonscad/pythonscad/issues/686)) ([27a1816](https://github.com/pythonscad/pythonscad/commit/27a1816671266d86d6910596f5d4a9dc1757d35f))
* **macos:** correct dock icon and fix theme mismatch in preferences ([#670](https://github.com/pythonscad/pythonscad/issues/670), [#671](https://github.com/pythonscad/pythonscad/issues/671)) ([#675](https://github.com/pythonscad/pythonscad/issues/675)) ([b89ce51](https://github.com/pythonscad/pythonscad/commit/b89ce51639b40f47a67488a9f7fc50400ac08928))
* **macos:** replace deprecated kUTTypePNG with CFSTR("public.png") (closes [#647](https://github.com/pythonscad/pythonscad/issues/647)) ([#651](https://github.com/pythonscad/pythonscad/issues/651)) ([84d7f83](https://github.com/pythonscad/pythonscad/commit/84d7f839e172bd70317370304b66facc1a51092a))
* **nsis:** split ARP keys by install scope and refine elevation UX ([#702](https://github.com/pythonscad/pythonscad/issues/702)) ([ef8d6f0](https://github.com/pythonscad/pythonscad/commit/ef8d6f0f8395438761a53043053d85865d020254))
* **pip:** ship all lib3mf source variants in PyPI sdist ([#709](https://github.com/pythonscad/pythonscad/issues/709)) ([9afc7ff](https://github.com/pythonscad/pythonscad/commit/9afc7ffc18cfcd0fbe03131c6ad38761d6f09b2c))
* **pre-commit:** exclude changelog from markdownlint validation ([#666](https://github.com/pythonscad/pythonscad/issues/666)) ([eb54833](https://github.com/pythonscad/pythonscad/commit/eb5483312d9c732b31f022d4f852312d1e74e522))
* **python:** correct osimport() defaults for stroke and dpi ([#707](https://github.com/pythonscad/pythonscad/issues/707)) ([7bab843](https://github.com/pythonscad/pythonscad/commit/7bab8436889b17d3602ca853539b976a8b54f4b6))
* **python:** finish python__setitem__ migration to python_pyobject_to_utf8 ([#611](https://github.com/pythonscad/pythonscad/issues/611)) ([4a16fa0](https://github.com/pythonscad/pythonscad/commit/4a16fa0a8584a06dde5e926de8de838ad137ac47))
* **python:** guard FrepNode include behind ENABLE_LIBFIVE ([#628](https://github.com/pythonscad/pythonscad/issues/628)) ([4494631](https://github.com/pythonscad/pythonscad/commit/44946314fbd1520d9acb662318ffa603367a545b))
* **python:** guard PyDict_SetDefaultRef polyfill behind PY_VERSION_HEX ([#602](https://github.com/pythonscad/pythonscad/issues/602)) ([5e21b27](https://github.com/pythonscad/pythonscad/commit/5e21b279aa1967049234c5dbfd702da183244600)), closes [#601](https://github.com/pythonscad/pythonscad/issues/601)
* **python:** handle multiline add_parameter in customizer prescan ([#567](https://github.com/pythonscad/pythonscad/issues/567)) ([af73762](https://github.com/pythonscad/pythonscad/commit/af73762868bc493212276504a21cb4bb1c67a79f)), closes [#566](https://github.com/pythonscad/pythonscad/issues/566)
* **python:** make python_numberval() reject non-parseable str inputs ([#610](https://github.com/pythonscad/pythonscad/issues/610)) ([d54ccfd](https://github.com/pythonscad/pythonscad/commit/d54ccfd0a0956422ea1f8b9737bcf585978fef5b))
* **python:** make solid + solid a union; add minkowski test via % ([#658](https://github.com/pythonscad/pythonscad/issues/658)) ([2c80577](https://github.com/pythonscad/pythonscad/commit/2c80577ecac9c128a268223e9a698510b429c1ed)), closes [#657](https://github.com/pythonscad/pythonscad/issues/657)
* **python:** plug PyOpenSCADObjectToNodeMulti dict leak ([#596](https://github.com/pythonscad/pythonscad/issues/596)) ([#603](https://github.com/pythonscad/pythonscad/issues/603)) ([ad76ba9](https://github.com/pythonscad/pythonscad/commit/ad76ba9ef5bd668aa6a46c714370dd1a1e9ceb20))
* **python:** polyfill PyModule_AddObjectRef for Python 3.9 builds ([#619](https://github.com/pythonscad/pythonscad/issues/619)) ([508555a](https://github.com/pythonscad/pythonscad/commit/508555aaf5868842a00815329b529480016585e4)), closes [#617](https://github.com/pythonscad/pythonscad/issues/617)
* **python:** raise TypeError on non-str dict keys in export() and similar APIs ([#595](https://github.com/pythonscad/pythonscad/issues/595)) ([cbbac27](https://github.com/pythonscad/pythonscad/commit/cbbac27397045af8fd37a777e34c022bf50bfd42))
* **python:** sweep PyBytes_AS_STRING(NULL) UB out of pyopenscad/pyconversion ([#608](https://github.com/pythonscad/pythonscad/issues/608)) ([2b46704](https://github.com/pythonscad/pythonscad/commit/2b46704751a74123aea558c2c541008973a44946))
* **resize:** resize resulted in inconsistent behavior ([22017dd](https://github.com/pythonscad/pythonscad/commit/22017dd241f0d603c4ff5f28af11a81919b210df))
* **resize:** resize resulted in inconsistent behavior ([a222605](https://github.com/pythonscad/pythonscad/commit/a2226050612f1da77b8fc107e0c105689111526d))
* resolve dangling pointer and free-nonheap-object bugs (closes [#644](https://github.com/pythonscad/pythonscad/issues/644)) ([#649](https://github.com/pythonscad/pythonscad/issues/649)) ([de7a4d5](https://github.com/pythonscad/pythonscad/commit/de7a4d58351494f254ce48203e1bd89287f95cba))
* **svg:** fix function of osimport:stroke parameter ([#577](https://github.com/pythonscad/pythonscad/issues/577)) ([9c95792](https://github.com/pythonscad/pythonscad/commit/9c9579216bfebcf29f634bd3c3e6caab097bbbaf))
* **svg:** improved svg output ([ead58fc](https://github.com/pythonscad/pythonscad/commit/ead58fce63658da992f83b94b18781b9fc5385c4))
* **text:** work around fontconfig 2.18.0 app-font scoring regression ([#691](https://github.com/pythonscad/pythonscad/issues/691)) ([4d06ac2](https://github.com/pythonscad/pythonscad/commit/4d06ac23807f379e3ba3cb243a5d383ecb21a63f))


### Documentation

* add release announcement for v1.0.0 ([#714](https://github.com/pythonscad/pythonscad/issues/714)) ([2444c84](https://github.com/pythonscad/pythonscad/commit/2444c84b4c6c224153ae42beb30c59482933131b))
* clarify osuse/osinclude usage and deprecation ([#589](https://github.com/pythonscad/pythonscad/issues/589)) ([4d65aa6](https://github.com/pythonscad/pythonscad/commit/4d65aa6619e9229aa45a5643bced911a85e98d7a))
* use slices instead of fn for linear_extrude with python function ([#593](https://github.com/pythonscad/pythonscad/issues/593)) ([2bdb5c2](https://github.com/pythonscad/pythonscad/commit/2bdb5c2d44528e50eea9de12b026d7c3451f57bd)), closes [#578](https://github.com/pythonscad/pythonscad/issues/578)

## [0.20.0](https://github.com/pythonscad/pythonscad/compare/v0.19.1...v0.20.0) (2026-04-13)


### Features

* **gui:** enable session management by default ([#553](https://github.com/pythonscad/pythonscad/issues/553)) ([097f26c](https://github.com/pythonscad/pythonscad/commit/097f26cb52d3304bad44534dcf449952216c33f4))
* **gui:** log terminal notice on single-instance IPC handoff ([#552](https://github.com/pythonscad/pythonscad/issues/552)) ([b27aca0](https://github.com/pythonscad/pythonscad/commit/b27aca05e0611a8242ba0201392c5fc2b984fd7f))
* **gui:** session restore, customizer params without F5, dry-run safety ([#415](https://github.com/pythonscad/pythonscad/issues/415)) ([0078525](https://github.com/pythonscad/pythonscad/commit/0078525cc47653afb0f5f220ade97c4f3107a3b0))
* **oversample:** add dynamic method ([61a25c7](https://github.com/pythonscad/pythonscad/commit/61a25c71feb0f2f08b01c2ac1b70ec5e3d73d7aa))
* **oversample:** more work ([681be5a](https://github.com/pythonscad/pythonscad/commit/681be5a48f060573ecc8ee0ed191d1af8bb8266b))


### Bug Fixes

* **chore:** undo wrong files ([48f8cc7](https://github.com/pythonscad/pythonscad/commit/48f8cc728a435247116bdca7525bb8d458158ee2))
* **crash:** right Click works better ([7130b80](https://github.com/pythonscad/pythonscad/commit/7130b803bc0d5288145b23ade34d55fdf839409e))
* **crash:** right Click works better ([e89716b](https://github.com/pythonscad/pythonscad/commit/e89716b78185fac6fcc137dc2d7d24988b1e177b))
* fix typo / terminology in code comments ([74b0cf2](https://github.com/pythonscad/pythonscad/commit/74b0cf2317be5e0fe0582e03f392f59de126e66a))
* **gui:** align save-as path, filters, and untitled names with editor language ([#541](https://github.com/pythonscad/pythonscad/issues/541)) ([cd2ba3e](https://github.com/pythonscad/pythonscad/commit/cd2ba3e8511de7e74c64b087a9f0d11d179610c9))
* **gui:** session restore and CLI prompt for missing design files ([#548](https://github.com/pythonscad/pythonscad/issues/548)) ([8477ee3](https://github.com/pythonscad/pythonscad/commit/8477ee3d8825888a8d894d2d96a1046b278e436e))
* **gui:** skip stale-path session dialog for default Untitled files ([#546](https://github.com/pythonscad/pythonscad/issues/546)) ([b3c27f3](https://github.com/pythonscad/pythonscad/commit/b3c27f3af64cdd6d0783bb5a711b46e31118afc6))
* **gui:** use QStandardPaths for session/lock file directory on all platforms ([#540](https://github.com/pythonscad/pythonscad/issues/540)) ([c54c9f6](https://github.com/pythonscad/pythonscad/commit/c54c9f6a430d76f4f2fdae56bb0ee42178100f29))
* **measure:** show correct vertex indexes again ([a8c3e64](https://github.com/pythonscad/pythonscad/commit/a8c3e6483c9aa18c96b1525c3fea89f135efbe73))
* remove duplicate definition of `GeometryEvaluator::applyHull3D(const Geometry::Geometries&)` from src/geometry/GeometryEvaluator.cc ([7e012d4](https://github.com/pythonscad/pythonscad/commit/7e012d4157f92a026c70aad77ec059b868c955af))
* **sync:** undo wrong color ([fb2eee9](https://github.com/pythonscad/pythonscad/commit/fb2eee9f647f956107b8edc32e639311f34c9126))
* update application icon in Windows resource file ([#543](https://github.com/pythonscad/pythonscad/issues/543)) ([d9e3c0c](https://github.com/pythonscad/pythonscad/commit/d9e3c0cae943e4ead5f2ae7528f1a38aef9e761b))
* update nightly icon references in Windows resource file ([#544](https://github.com/pythonscad/pythonscad/issues/544)) ([5f6ab29](https://github.com/pythonscad/pythonscad/commit/5f6ab296aea05ab7dc2add69657a3c224b75e6e6))


### Documentation

* complete Python API cheatsheet and reference documentation ([#531](https://github.com/pythonscad/pythonscad/issues/531)) ([c137d89](https://github.com/pythonscad/pythonscad/commit/c137d89b2227789956884b7b21ecf4d9fecd662d))
* overhaul the upstream-sync documentation ([#538](https://github.com/pythonscad/pythonscad/issues/538)) ([4ba1f8b](https://github.com/pythonscad/pythonscad/commit/4ba1f8b1e86ece9b6a2f0b73f98c5e9814a86bc5))

## [0.19.1](https://github.com/pythonscad/pythonscad/compare/v0.19.0...v0.19.1) (2026-03-31)


### Bug Fixes

* **cdr:** fix compilation on all platforms ([#529](https://github.com/pythonscad/pythonscad/issues/529)) ([6d41a47](https://github.com/pythonscad/pythonscad/commit/6d41a4701602d3719e043b49135af0f91f491a0a))

## [0.19.0](https://github.com/pythonscad/pythonscad/compare/v0.18.0...v0.19.0) (2026-03-31)


### Features

* add polyline primitive ([c87a2a6](https://github.com/pythonscad/pythonscad/commit/c87a2a65ac3a5b7566c14059d305d8bcbe4c2cb8))
* add polyline primitive ([9eae810](https://github.com/pythonscad/pythonscad/commit/9eae81080e86ec05d741c7563f4806e904b5a084))
* add support for importing corel-draw images ([#503](https://github.com/pythonscad/pythonscad/issues/503)) ([ff73f82](https://github.com/pythonscad/pythonscad/commit/ff73f8217f21a4568a8b937e561803a7f14b27eb))
* **add:** update icons-svg-default.scad source for gc, ps, stp icons (previous effort was manually hacked using Inkscape) ([2a81464](https://github.com/pythonscad/pythonscad/commit/2a814647d8e79232a5ee79f25c2eaa60b5ff98fe))
* **gcode:** optimize object order ([#526](https://github.com/pythonscad/pythonscad/issues/526)) ([02ef8ba](https://github.com/pythonscad/pythonscad/commit/02ef8bafbf98c3b489e0ebbfd7328b789b5446c5))
* **gui:** add icons for GC, PS, STP ([#501](https://github.com/pythonscad/pythonscad/issues/501)) ([2a81464](https://github.com/pythonscad/pythonscad/commit/2a814647d8e79232a5ee79f25c2eaa60b5ff98fe))
* **gui:** add icons for GC, PS, STP (fix typo, edit filename, not extension) ([2a81464](https://github.com/pythonscad/pythonscad/commit/2a814647d8e79232a5ee79f25c2eaa60b5ff98fe))
* **gui:** add icons for GC, PS, STP updating icons-chokusen and icons-chokusen-dark .qrc files ([2a81464](https://github.com/pythonscad/pythonscad/commit/2a814647d8e79232a5ee79f25c2eaa60b5ff98fe))
* **gui:** update MainWindow.ui for GC, PS, and STP icons ([2a81464](https://github.com/pythonscad/pythonscad/commit/2a814647d8e79232a5ee79f25c2eaa60b5ff98fe))
* **polyline:** add 3D support ([#528](https://github.com/pythonscad/pythonscad/issues/528)) ([d40f991](https://github.com/pythonscad/pythonscad/commit/d40f991802563ec6b7ad6401cf9ef7d798622fd2))
* **svg,gcode:** SVG class and &lt;style&gt; rules; G-code outlines sorted by area ([#525](https://github.com/pythonscad/pythonscad/issues/525)) ([ec48f89](https://github.com/pythonscad/pythonscad/commit/ec48f89912a4f4ce92ee8eca487517040ba1603e))


### Bug Fixes

* **2d:** improve cleanUnion function ([#519](https://github.com/pythonscad/pythonscad/issues/519)) ([e7c89e2](https://github.com/pythonscad/pythonscad/commit/e7c89e2b7cadebeee43dcc3307b705c04d5024a3))
* add feedAdd property ([cc8c617](https://github.com/pythonscad/pythonscad/commit/cc8c61757362e91e75c9a54306763aede5b86e13))
* add feedAdd property ([a25338d](https://github.com/pythonscad/pythonscad/commit/a25338ddfe5af85606e3b2a89a187db1e3ab7051))
* crash and various and issues/bugfixes with polyline/gcode ([#513](https://github.com/pythonscad/pythonscad/issues/513)) ([863d2ed](https://github.com/pythonscad/pythonscad/commit/863d2ed0e2a4e7a86258db5cc791cd8f856bf72d))
* **gui:** guard against null modinst and path in right-click context menu ([#6693](https://github.com/pythonscad/pythonscad/issues/6693)) ([f20a42b](https://github.com/pythonscad/pythonscad/commit/f20a42b458dba0698a540d31a06cf96106e4503a))
* lazy collider is not used anymore ([2a9ac2b](https://github.com/pythonscad/pythonscad/commit/2a9ac2bcea98050fbc590a61874380f281d81596))
* **polygon:** add discretizer as cache key ([#518](https://github.com/pythonscad/pythonscad/issues/518)) ([ff8f3ad](https://github.com/pythonscad/pythonscad/commit/ff8f3ad603df16e9db87107642224561215a567c))
* prevent font family prefix-matching bug in QFontComboBox ([#6708](https://github.com/pythonscad/pythonscad/issues/6708)) ([afaac53](https://github.com/pythonscad/pythonscad/commit/afaac53349187dcbbef162080f2d67aedce350f6))
* **python:** parse Python from editor buffer, not lastCompiledDoc ([#522](https://github.com/pythonscad/pythonscad/issues/522)) ([0352e1b](https://github.com/pythonscad/pythonscad/commit/0352e1b384bab2a58ead54cdbb5fbfaae1080afb))
* **python:** trust dialog once; reopen and menu to trust ([#523](https://github.com/pythonscad/pythonscad/issues/523)) ([1bed53b](https://github.com/pythonscad/pythonscad/commit/1bed53b88545f76a3ffb5f9145a568af212f681a))
* rectified transform ([757511a](https://github.com/pythonscad/pythonscad/commit/757511a3c4bd99c05402f6f7cb2f98ecf2410b08))
* rectified transform ([c0d5a0b](https://github.com/pythonscad/pythonscad/commit/c0d5a0b02edf016f7fd1ef4eb3717f30cb25fa8c))
* removed debug stuff ([7c1408a](https://github.com/pythonscad/pythonscad/commit/7c1408a47b8c357df116125da3871d5735248f18))
* small bug in pylaser which resulted in short plugs ([64b13eb](https://github.com/pythonscad/pythonscad/commit/64b13eb315f157a6e2a5ca5b8b94e49990107399))

## [0.18.0](https://github.com/pythonscad/pythonscad/compare/v0.17.0...v0.18.0) (2026-03-09)


### Features

* prepare project for PyPI publishing ([#493](https://github.com/pythonscad/pythonscad/issues/493)) ([3cb54e0](https://github.com/pythonscad/pythonscad/commit/3cb54e06f2508cab7969107ae6fb08c21acac92e))


### Bug Fixes

* **build:** add PORTABLE_BINARY=ON to Windows and macOS release builds ([#500](https://github.com/pythonscad/pythonscad/issues/500)) ([a4a2acc](https://github.com/pythonscad/pythonscad/commit/a4a2acc6f9d16bacf65a16ecd3ed4606bfa738fc)), closes [#497](https://github.com/pythonscad/pythonscad/issues/497)
* **gui:** prevent dialog flickering on Qt5 caused by resize oscillation ([#499](https://github.com/pythonscad/pythonscad/issues/499)) ([5186eaf](https://github.com/pythonscad/pythonscad/commit/5186eaf8b03a1e0af892a18172783f035fca2af5))
* resolve Qt6 deprecation warnings in GUI code ([#479](https://github.com/pythonscad/pythonscad/issues/479)) ([a651b48](https://github.com/pythonscad/pythonscad/commit/a651b488b4a4656862ff87af2c08f3ad799a2bad))
* use Fusion style with explicit palettes for reliable cross-platform theming ([#490](https://github.com/pythonscad/pythonscad/issues/490)) ([5e6858b](https://github.com/pythonscad/pythonscad/commit/5e6858ba7828fafcbf9876a0e198bd595da63d1f))


### Documentation

* add rendervars() documentation ([#496](https://github.com/pythonscad/pythonscad/issues/496)) ([f26a430](https://github.com/pythonscad/pythonscad/commit/f26a430a2430b815d08ffe4271e29bd3d9b7742d))

## [0.17.0](https://github.com/pythonscad/pythonscad/compare/v0.16.0...v0.17.0) (2026-03-06)


### Features

* **setrender:** allow python code to set vieweing perspective ([#488](https://github.com/pythonscad/pythonscad/issues/488)) ([de1bde4](https://github.com/pythonscad/pythonscad/commit/de1bde4a0b6219e36703f8263c841dffad0a995d))


### Bug Fixes

* open New Window with Untitled.py tab instead of Untitled.scad ([#489](https://github.com/pythonscad/pythonscad/issues/489)) ([de36a27](https://github.com/pythonscad/pythonscad/commit/de36a27bfe09d2a1a5a4f341f1a96b32456a4090))
* resolve cppcheck findings in src/python/ ([#483](https://github.com/pythonscad/pythonscad/issues/483)) ([abc74b1](https://github.com/pythonscad/pythonscad/commit/abc74b12b30a1d69201cbc853e8316c0a28acead))

## [0.16.0](https://github.com/pythonscad/pythonscad/compare/v0.15.1...v0.16.0) (2026-02-28)


### Features

* **python:** add .size, .position, and .bbox properties for 2D objects ([#474](https://github.com/pythonscad/pythonscad/issues/474)) ([68ecbde](https://github.com/pythonscad/pythonscad/commit/68ecbdefae61abd113ca1be48567d811131bf7f7))

## [0.15.1](https://github.com/pythonscad/pythonscad/compare/v0.15.0...v0.15.1) (2026-02-25)


### Bug Fixes

* auto parameter was not evaluated in resize ([#466](https://github.com/pythonscad/pythonscad/issues/466)) ([aa1f48a](https://github.com/pythonscad/pythonscad/commit/aa1f48a6cad6551039fc95d9c331d760a73bcf17))
* laser tests ([59b0fc7](https://github.com/pythonscad/pythonscad/commit/59b0fc75cd99022279133883466e0ee24251a002))
* prevent segfault when returning Py_None, Py_True and Py_False ([0518066](https://github.com/pythonscad/pythonscad/commit/0518066434f99f75becbcdeed9b9dc5cc916b1a0))
* **windows:** pass release version to CMake to avoid -dirty in package filenames ([#455](https://github.com/pythonscad/pythonscad/issues/455)) ([27d4e67](https://github.com/pythonscad/pythonscad/commit/27d4e6762c8051fa8ba7ea47ed3298fb50970fe6))

## [0.15.0](https://github.com/pythonscad/pythonscad/compare/v0.14.2...v0.15.0) (2026-02-16)


### Features

* **release:** AppImage signing, release checksums, downloads page improvements ([#454](https://github.com/pythonscad/pythonscad/issues/454)) ([8bea546](https://github.com/pythonscad/pythonscad/commit/8bea546696a9f3e03a6941b474913a086a5f3b05))

## [0.14.2](https://github.com/pythonscad/pythonscad/compare/v0.14.1...v0.14.2) (2026-02-15)


### Bug Fixes

* add latest pylaser.py file ([01af6cd](https://github.com/pythonscad/pythonscad/commit/01af6cd7ca04dc1e0802f55f0bbb7cdb9da1c942))
* **macos:** resolve spctl framework validation on macOS 15 and add validation checks ([#451](https://github.com/pythonscad/pythonscad/issues/451)) ([daae2c6](https://github.com/pythonscad/pythonscad/commit/daae2c6ec2d82445ef8a6282c385442e000eaa57))

## [0.14.1](https://github.com/pythonscad/pythonscad/compare/v0.14.0...v0.14.1) (2026-02-13)


### Bug Fixes

* **ci:** validate SFTP secrets and quote host in ssh-keyscan ([#449](https://github.com/pythonscad/pythonscad/issues/449)) ([b17d375](https://github.com/pythonscad/pythonscad/commit/b17d37507b865b3c1c164488c9f4f70419742351))

## [0.14.0](https://github.com/pythonscad/pythonscad/compare/v0.13.0...v0.14.0) (2026-02-13)


### Features

* **macos:** add code signing and notarization for release builds ([#447](https://github.com/pythonscad/pythonscad/issues/447)) ([07172e3](https://github.com/pythonscad/pythonscad/commit/07172e3bd463292244b66ed91bd31eb672652f18))


### Bug Fixes

* added missing include ([30d828b](https://github.com/pythonscad/pythonscad/commit/30d828b747536487cfdbad9ce95808f03aec0049))
* additional sync to upstream/master ([ef871b6](https://github.com/pythonscad/pythonscad/commit/ef871b68a3c40df76d50ab8e8e164df05b7f1d01))
* compiles ([dfe60b4](https://github.com/pythonscad/pythonscad/commit/dfe60b4eded34243091ad092da02eb9f64f2029b))
* **pip:** add minkowski.cpp to manifold sources for pip build ([f05d185](https://github.com/pythonscad/pythonscad/commit/f05d18571bd2a8aeeb07484a835489e0fb70db8b))
* sync all in src/core ([060942a](https://github.com/pythonscad/pythonscad/commit/060942a930ae736416fa2b7e36d4ba853f2beb25))
* sync in src/geometry ([72e9ad8](https://github.com/pythonscad/pythonscad/commit/72e9ad81f8695c565be7f492040c06aec91ed288))

## [0.13.0](https://github.com/pythonscad/pythonscad/compare/v0.12.3...v0.13.0) (2026-02-10)


### Features

* add hasattr, getattr, setattr ([1bf0ddf](https://github.com/pythonscad/pythonscad/commit/1bf0ddfbc0a7928118cd49b072936bb128929341))
* add hasattr, getattr, setattr ([b70016c](https://github.com/pythonscad/pythonscad/commit/b70016ca788e24fe2972a7f03cb59aedd76f5ea7))
* added gcode init and exit code ([da7013a](https://github.com/pythonscad/pythonscad/commit/da7013a7aa4d1d669acc89f73fe336daaea36551))
* added gcode init and exit code ([e52d766](https://github.com/pythonscad/pythonscad/commit/e52d766af6eec5ed50e3c32829ad299600af2690))
* enable libfive across all platforms and fix Python module path ([#427](https://github.com/pythonscad/pythonscad/issues/427)) ([c15e8aa](https://github.com/pythonscad/pythonscad/commit/c15e8aae30be34bd4ee39b0be958b6ef96f1e0a2))
* solids are iteratble ([765a289](https://github.com/pythonscad/pythonscad/commit/765a2897095ce4711e6384d88ad3547c3079be1e))


### Bug Fixes

* cleaned 7 tests ([1bfdb1d](https://github.com/pythonscad/pythonscad/commit/1bfdb1d38f90f1fb00c3c1ad597733759d41fdf2))
* filter git describe to match only PythonSCAD version tags ([de9223d](https://github.com/pythonscad/pythonscad/commit/de9223d4097f85144749d385301ffd67a2fa92f8))
* filter git describe to match only PythonSCAD version tags ([a9d5262](https://github.com/pythonscad/pythonscad/commit/a9d526283caf482cc0fe09f8b56fb21bac0092bb))
* fixed plan script ([3ade205](https://github.com/pythonscad/pythonscad/commit/3ade2059687fa4c7826fbc49e00c7560c56f6b45))
* Merge commit '030f55de832cd024c64c489a440180d7c3725303' into sync/openscad-2026-02-03 ([fe3d4a2](https://github.com/pythonscad/pythonscad/commit/fe3d4a2f2bf5a45ea14e31d78de2f86bb0395cef))
* minor sync ([9fa18b6](https://github.com/pythonscad/pythonscad/commit/9fa18b625a0480e69a8143b1ca3e20d041733aa4))
* switch clang-tidy to install qt6 dependencies as that's the new default ([857c2f2](https://github.com/pythonscad/pythonscad/commit/857c2f290aa5e612a3720341f903f71c11029e16))

## [0.12.3](https://github.com/pythonscad/pythonscad/compare/v0.12.2...v0.12.3) (2026-02-02)


### Bug Fixes

* **build:** enable PORTABLE_BINARY for Debian/APT and RPM package builds ([#418](https://github.com/pythonscad/pythonscad/issues/418)) ([582f989](https://github.com/pythonscad/pythonscad/commit/582f98927abf191894f11c027097a79ebd97b0a5))

## [0.12.2](https://github.com/pythonscad/pythonscad/compare/v0.12.1...v0.12.2) (2026-01-30)


### Documentation

* **web:** upstream sync ([#412](https://github.com/pythonscad/pythonscad/issues/412)) ([46e17ab](https://github.com/pythonscad/pythonscad/commit/46e17ab6c61f713ee10e62a842bdfb83c90cce22))

## [0.12.1](https://github.com/pythonscad/pythonscad/compare/v0.12.0...v0.12.1) (2026-01-29)


### Bug Fixes

* **python:** fix segfault and reference counting bugs in CSG operators ([#407](https://github.com/pythonscad/pythonscad/issues/407)) ([a016057](https://github.com/pythonscad/pythonscad/commit/a016057dcb01c60e677182832580881e62169839))
* **windows:** remove '-dirty' suffix from build version in package filenames ([#409](https://github.com/pythonscad/pythonscad/issues/409)) ([7963144](https://github.com/pythonscad/pythonscad/commit/7963144a3e3ef306422c2d5ab4e9056ec63ecbfc))

## [0.12.0](https://github.com/pythonscad/pythonscad/compare/v0.11.0...v0.12.0) (2026-01-28)


### Features

* add GUI theme preference (light/dark/auto) with native look for light mode ([#405](https://github.com/pythonscad/pythonscad/issues/405)) ([3a1fe90](https://github.com/pythonscad/pythonscad/commit/3a1fe900f2a49e464966f56c23450ae3a5f12c1f))

## [0.11.0](https://github.com/pythonscad/pythonscad/compare/v0.10.4...v0.11.0) (2026-01-27)


### Features

* **macos:** improve DMG install experience and fix release build ([#401](https://github.com/pythonscad/pythonscad/issues/401)) ([f9cccb3](https://github.com/pythonscad/pythonscad/commit/f9cccb3a1c5c085f56a64396131559af50a9af76))

## [0.10.4](https://github.com/pythonscad/pythonscad/compare/v0.10.3...v0.10.4) (2026-01-26)


### Bug Fixes

* include filename in warnings for files included via osuse() ([#387](https://github.com/pythonscad/pythonscad/issues/387)) ([#397](https://github.com/pythonscad/pythonscad/issues/397)) ([103fa36](https://github.com/pythonscad/pythonscad/commit/103fa36272e9e76ac9d628e82ef276a6c8b0bff5))
* negative offset3d creates correct number of roundings ([#392](https://github.com/pythonscad/pythonscad/issues/392)) ([d62134e](https://github.com/pythonscad/pythonscad/commit/d62134ed78fa4579a72bc3d6b85711c3d4cb6809))
* **python:** handle $-variables correctly when calling functions via osuse() ([#386](https://github.com/pythonscad/pythonscad/issues/386)) ([#398](https://github.com/pythonscad/pythonscad/issues/398)) ([900afa4](https://github.com/pythonscad/pythonscad/commit/900afa47ab56be7639218ad28e70d6907c5a038c))

## [0.10.3](https://github.com/pythonscad/pythonscad/compare/v0.10.2...v0.10.3) (2026-01-23)


### Bug Fixes

* **ci:** mark published release as latest in GitHub ([#394](https://github.com/pythonscad/pythonscad/issues/394)) ([30f22bf](https://github.com/pythonscad/pythonscad/commit/30f22bf676fdb92ad94dbe5dabeb2e5d1241f704))
* disable -march=native for portable AppImage builds ([#395](https://github.com/pythonscad/pythonscad/issues/395)) ([390cf27](https://github.com/pythonscad/pythonscad/commit/390cf27773baaa47fc3ccd0ef370bd96f2d00f3f))

## [0.10.2](https://github.com/pythonscad/pythonscad/compare/v0.10.1...v0.10.2) (2026-01-22)


### Bug Fixes

* **spec:** correct man page reference from openscad to pythonscad ([#385](https://github.com/pythonscad/pythonscad/issues/385)) ([b9fb68c](https://github.com/pythonscad/pythonscad/commit/b9fb68c1d869a95b7895904509dafb95e987c66c))

## [0.10.1](https://github.com/pythonscad/pythonscad/compare/v0.10.0...v0.10.1) (2026-01-21)


### Documentation

* migrate manpage from openscad to pythonscad with new options ([#383](https://github.com/pythonscad/pythonscad/issues/383)) ([62a23be](https://github.com/pythonscad/pythonscad/commit/62a23be9edb06b722162026b2be9d47c2ff74e0e))

## [0.10.0](https://github.com/pythonscad/pythonscad/compare/v0.9.1...v0.10.0) (2026-01-21)


### Features

* better lasercutter support ([#374](https://github.com/pythonscad/pythonscad/issues/374)) ([521e500](https://github.com/pythonscad/pythonscad/commit/521e5009503443ccb297dab6166c1409be98a7a0))


### Bug Fixes

* use PythonSCAD icon in application overview ([b8292a4](https://github.com/pythonscad/pythonscad/commit/b8292a498330c53266de07fc3afb3b107bc27f91))
* use PythonSCAD icon in application overview ([cefb7d5](https://github.com/pythonscad/pythonscad/commit/cefb7d5694b85d22689d8b69d4a949b96d0044b8)), closes [#376](https://github.com/pythonscad/pythonscad/issues/376)

## [0.9.1](https://github.com/pythonscad/pythonscad/compare/v0.9.0...v0.9.1) (2026-01-21)


### Documentation

* **web:** various improvements to the website ([#377](https://github.com/pythonscad/pythonscad/issues/377)) ([56ddc34](https://github.com/pythonscad/pythonscad/commit/56ddc34f979734102a5aac6421990fbbbe708a79))

## [0.9.0](https://github.com/pythonscad/pythonscad/compare/v0.8.31...v0.9.0) (2026-01-20)


### Features

* **ci:** add native Windows packaging workflow ([#371](https://github.com/pythonscad/pythonscad/issues/371)) ([88e06fa](https://github.com/pythonscad/pythonscad/commit/88e06fad708b4cdcc381ac2d19aa581383875038))
* **python:** extend add_parameter() with customizer options ([#368](https://github.com/pythonscad/pythonscad/issues/368)) ([2781253](https://github.com/pythonscad/pythonscad/commit/27812538fceca260f5352ed04521a8f6c5c4993c))


### Bug Fixes

* updated tests ([0efb4a3](https://github.com/pythonscad/pythonscad/commit/0efb4a35102d0cee37a37b6b94e656a710bde685))

## [0.8.31](https://github.com/pythonscad/pythonscad/compare/v0.8.30...v0.8.31) (2026-01-16)


### Bug Fixes

* **ci:** fix keygrip extraction for RPM 6.x signing ([#366](https://github.com/pythonscad/pythonscad/issues/366)) ([5d3b069](https://github.com/pythonscad/pythonscad/commit/5d3b0697c82ad3de3b12aa7f989c637fff9ac7d0))

## [0.8.30](https://github.com/pythonscad/pythonscad/compare/v0.8.29...v0.8.30) (2026-01-16)


### Bug Fixes

* **ci:** fix RPM signing for Fedora 43 (RPM 6.x) ([#363](https://github.com/pythonscad/pythonscad/issues/363)) ([c3d6eb2](https://github.com/pythonscad/pythonscad/commit/c3d6eb291d67eea43db466dc24ad542b4ffbca2d))

## [0.8.29](https://github.com/pythonscad/pythonscad/compare/v0.8.28...v0.8.29) (2026-01-16)


### Bug Fixes

* **ci:** import GPG public key to RPM keyring for signature verification ([#361](https://github.com/pythonscad/pythonscad/issues/361)) ([5c990d1](https://github.com/pythonscad/pythonscad/commit/5c990d105ce1c2dee262bae9be2700b712350dfe))

## [0.8.28](https://github.com/pythonscad/pythonscad/compare/v0.8.27...v0.8.28) (2026-01-16)


### Bug Fixes

* **ci:** fix GPG signing and unify build matrices ([#357](https://github.com/pythonscad/pythonscad/issues/357)) ([f2114a8](https://github.com/pythonscad/pythonscad/commit/f2114a8616b8243c072be581704174f1e5325bbb))
* **web:** use theme CSS variables for cheatsheet dark mode support ([#358](https://github.com/pythonscad/pythonscad/issues/358)) ([38f956e](https://github.com/pythonscad/pythonscad/commit/38f956eee0cb978975763233f49aae883c37e84c))

## [0.8.27](https://github.com/pythonscad/pythonscad/compare/v0.8.26...v0.8.27) (2026-01-15)


### Bug Fixes

* **ci:** use prerelease instead of draft for release workflow ([#351](https://github.com/pythonscad/pythonscad/issues/351)) ([148fc2a](https://github.com/pythonscad/pythonscad/commit/148fc2a6f0eee57d3a0b26a0ab39e009818ccdcc))

## [0.8.26](https://github.com/pythonscad/pythonscad/compare/v0.8.25...v0.8.26) (2026-01-14)


### Features

* **web:** improve releases page and add cheat sheet ([#348](https://github.com/pythonscad/pythonscad/issues/348)) ([821a064](https://github.com/pythonscad/pythonscad/commit/821a0643d6d29340445d382177b4a8cab0aa5150))

## [0.8.25](https://github.com/pythonscad/pythonscad/compare/v0.8.24...v0.8.25) (2026-01-14)


### Bug Fixes

* **ci:** AppImage libfive dependency, Qt5 support, ARM64 support, and distribution updates ([#347](https://github.com/pythonscad/pythonscad/issues/347)) ([c4f90fe](https://github.com/pythonscad/pythonscad/commit/c4f90fee300df4c3a0afb2a6c986a0db60db3038))
* **ci:** resolve RPM signing passphrase issue ([#345](https://github.com/pythonscad/pythonscad/issues/345)) ([2defd11](https://github.com/pythonscad/pythonscad/commit/2defd1163cd5e4f0067cc67632ae3eacb33fe4b5))

## [0.8.24](https://github.com/pythonscad/pythonscad/compare/v0.8.23...v0.8.24) (2026-01-14)


### Features

* add installation documentation to website ([#342](https://github.com/pythonscad/pythonscad/issues/342)) ([b397940](https://github.com/pythonscad/pythonscad/commit/b3979403ef422d76f73591bccfd6f51bf1ab855d))


### Bug Fixes

* **rpm:** resolve RPM build failures by forcing static linking ([#341](https://github.com/pythonscad/pythonscad/issues/341)) ([5059125](https://github.com/pythonscad/pythonscad/commit/50591251c51b55b30ade401e213533968d39faa0))
* uv ([460b288](https://github.com/pythonscad/pythonscad/commit/460b288b21795b37b194346547168aac3f41dd55))

## [0.8.23](https://github.com/pythonscad/pythonscad/compare/v0.8.22...v0.8.23) (2026-01-13)


### Bug Fixes

* **rpm:** resolve build failures and missing package signatures ([#336](https://github.com/pythonscad/pythonscad/issues/336)) ([3bf2d36](https://github.com/pythonscad/pythonscad/commit/3bf2d36b4a5359385e58a06cede3c31f7fb5c8c8))

## [0.8.22](https://github.com/pythonscad/pythonscad/compare/v0.8.21...v0.8.22) (2026-01-13)


### Features

* **web:** add website ([#334](https://github.com/pythonscad/pythonscad/issues/334)) ([7aefdd9](https://github.com/pythonscad/pythonscad/commit/7aefdd9c0b028dfb027c2429f44f92e758d4b503))

## [0.8.21](https://github.com/pythonscad/pythonscad/compare/v0.8.20...v0.8.21) (2026-01-13)


### Features

* **ci:** add automated website deployment workflow ([#332](https://github.com/pythonscad/pythonscad/issues/332)) ([0a9cc3a](https://github.com/pythonscad/pythonscad/commit/0a9cc3a48ad3567c316c63c00f1efadfae4859d3))


### Bug Fixes

* **build:** auto-generate lexer and parser files during pip install ([#329](https://github.com/pythonscad/pythonscad/issues/329)) ([202ae08](https://github.com/pythonscad/pythonscad/commit/202ae08664efdd76833f469d3a6e3726f44ccc4c))
* **macos:** correct CFBundleExecutable to match actual binary name ([#327](https://github.com/pythonscad/pythonscad/issues/327)) ([b7c8991](https://github.com/pythonscad/pythonscad/commit/b7c8991f557e976ae590f6fcbf22444ec095fee5))
* **windows:** bundle MSYS2 Python runtime for MXE cross-compiled builds ([#330](https://github.com/pythonscad/pythonscad/issues/330)) ([68fdb86](https://github.com/pythonscad/pythonscad/commit/68fdb86005b98cad9baffb75ed822b23d7cada9b)), closes [#328](https://github.com/pythonscad/pythonscad/issues/328)

## [0.8.20](https://github.com/pythonscad/pythonscad/compare/v0.8.19...v0.8.20) (2026-01-12)


### Bug Fixes

* **ci:** correct package file paths in APT repository ([#325](https://github.com/pythonscad/pythonscad/issues/325)) ([9d6b463](https://github.com/pythonscad/pythonscad/commit/9d6b463fbe564738272738990e5be7d118036791))

## [0.8.19](https://github.com/pythonscad/pythonscad/compare/v0.8.18...v0.8.19) (2026-01-12)


### Bug Fixes

* **ci:** correct shell syntax in APT repository migration ([#323](https://github.com/pythonscad/pythonscad/issues/323)) ([698a5f0](https://github.com/pythonscad/pythonscad/commit/698a5f0cd39b911e217414f4cb5a7076e9f72dca))

## [0.8.18](https://github.com/pythonscad/pythonscad/compare/v0.8.17...v0.8.18) (2026-01-12)


### Bug Fixes

* **ci:** use distribution-specific pools in APT repository ([#321](https://github.com/pythonscad/pythonscad/issues/321)) ([0201d61](https://github.com/pythonscad/pythonscad/commit/0201d6158a168f8d05bae8e5f5e72d303f901e91))

## [0.8.17](https://github.com/pythonscad/pythonscad/compare/v0.8.16...v0.8.17) (2026-01-12)


### Bug Fixes

* **ci:** fix issues with Debian macOS and Windows release builds ([#317](https://github.com/pythonscad/pythonscad/issues/317)) ([88cd316](https://github.com/pythonscad/pythonscad/commit/88cd316e3cffaa0212495d070d31742977bd051f))

## [0.8.16](https://github.com/pythonscad/pythonscad/compare/v0.8.15...v0.8.16) (2026-01-11)


### Bug Fixes

* **ci:** exclude MXE cross-compilation from MSYS2 Python detection ([#314](https://github.com/pythonscad/pythonscad/issues/314)) ([a1fafda](https://github.com/pythonscad/pythonscad/commit/a1fafda951e2cde3f9c18a30cab0ff147d3af35e))
* **ci:** fix apt-repo script exit and improve package naming ([#311](https://github.com/pythonscad/pythonscad/issues/311)) ([b12e6ad](https://github.com/pythonscad/pythonscad/commit/b12e6ad4b3246800be4c9459abfaeedc9fc3d6e0))
* **ci:** update libbrotlidec references to use bundled libbrotlicommon ([#313](https://github.com/pythonscad/pythonscad/issues/313)) ([e02af62](https://github.com/pythonscad/pythonscad/commit/e02af62154ded2168fe4f27d4bf5266c4913ca8d))
* **scripts:** extract heredoc Python code to separate script ([#307](https://github.com/pythonscad/pythonscad/issues/307)) ([9027d6d](https://github.com/pythonscad/pythonscad/commit/9027d6d268bd5ddfcd5506662c31230329245f47))

## [0.8.15](https://github.com/pythonscad/pythonscad/compare/v0.8.14...v0.8.15) (2026-01-10)


### Bug Fixes

* **ci:** use version-agnostic Python detection for Windows builds ([#309](https://github.com/pythonscad/pythonscad/issues/309)) ([50febc2](https://github.com/pythonscad/pythonscad/commit/50febc2e37e7e3091e56eeb110497cbd5460ad18))

## [0.8.14](https://github.com/pythonscad/pythonscad/compare/v0.8.13...v0.8.14) (2026-01-10)


### Bug Fixes

* **scripts:** allow bash variable expansion in update-apt-repo.sh ([#304](https://github.com/pythonscad/pythonscad/issues/304)) ([3440af7](https://github.com/pythonscad/pythonscad/commit/3440af714a6909cb8871af36e88ef740ae2d56f0))

## [0.8.13](https://github.com/pythonscad/pythonscad/compare/v0.8.12...v0.8.13) (2026-01-10)


### Bug Fixes

* **actions:** correct strategy structure; matrix include output ([#301](https://github.com/pythonscad/pythonscad/issues/301)) ([d5105a0](https://github.com/pythonscad/pythonscad/commit/d5105a0c94dfc368a21440a2be80b1ee80e7d143))

## [0.8.12](https://github.com/pythonscad/pythonscad/compare/v0.8.11...v0.8.12) (2026-01-10)


### Bug Fixes

* **ci:** write matrix output to GITHUB_OUTPUT file ([#299](https://github.com/pythonscad/pythonscad/issues/299)) ([b4be64f](https://github.com/pythonscad/pythonscad/commit/b4be64fa8e8ddc3876219eac3550a23608a41b7e))

## [0.8.11](https://github.com/pythonscad/pythonscad/compare/v0.8.10...v0.8.11) (2026-01-10)


### Features

* **ci:** support multiple Debian/Ubuntu distributions in APT repository ([#297](https://github.com/pythonscad/pythonscad/issues/297)) ([9bb88fc](https://github.com/pythonscad/pythonscad/commit/9bb88fc146ffc26542ad1ae5b41553a4b59e2ed3))

## [0.8.10](https://github.com/pythonscad/pythonscad/compare/v0.8.9...v0.8.10) (2026-01-09)


### Bug Fixes

* **ci:** add GPG passphrase support for repository signing ([#295](https://github.com/pythonscad/pythonscad/issues/295)) ([2239a97](https://github.com/pythonscad/pythonscad/commit/2239a977b98e8ebd2db7ba8e5fb4d721fa535f18))

## [0.8.9](https://github.com/pythonscad/pythonscad/compare/v0.8.8...v0.8.9) (2026-01-09)


### Bug Fixes

* correct path for installing generated openscad.1 man page ([#293](https://github.com/pythonscad/pythonscad/issues/293)) ([8aa58bc](https://github.com/pythonscad/pythonscad/commit/8aa58bc05ed3109bf467f1983fd5564609878501))
* evalauting fn for path_extrude again ([#287](https://github.com/pythonscad/pythonscad/issues/287)) ([61a1f7a](https://github.com/pythonscad/pythonscad/commit/61a1f7a713ad538cb4147df33d9dae28a17cfced))

## [0.8.8](https://github.com/pythonscad/pythonscad/compare/v0.8.7...v0.8.8) (2026-01-09)


### Features

* **python:** make add_parameter return value and add feature toggle ([#290](https://github.com/pythonscad/pythonscad/issues/290)) ([97c4c11](https://github.com/pythonscad/pythonscad/commit/97c4c115a4b4f92a83014618cf4ef8f5c56239d0))


### Documentation

* add CLAUDE.md for project guidance and development workf ([#288](https://github.com/pythonscad/pythonscad/issues/288)) ([67f075e](https://github.com/pythonscad/pythonscad/commit/67f075e4a1f57fce6c5dfa0405b6bafe07120231))

## [0.8.7](https://github.com/pythonscad/pythonscad/compare/v0.8.6...v0.8.7) (2026-01-06)


### Bug Fixes

* add GPG pinentry-mode loopback for non-interactive signing ([#284](https://github.com/pythonscad/pythonscad/issues/284)) ([05f075c](https://github.com/pythonscad/pythonscad/commit/05f075c7be5c28e2c1cbc02d0b5a16c1f941f245))
* disable qt5 builds in Windows workflows ([#286](https://github.com/pythonscad/pythonscad/issues/286)) ([5f99971](https://github.com/pythonscad/pythonscad/commit/5f9997158d0694ec047607d3b6f3b4edea52507c))

## [0.8.6](https://github.com/pythonscad/pythonscad/compare/v0.8.5...v0.8.6) (2026-01-06)


### Bug Fixes

* improve YUM repository version handling and fix first-run issues ([#282](https://github.com/pythonscad/pythonscad/issues/282)) ([d7a1555](https://github.com/pythonscad/pythonscad/commit/d7a1555cd964d1b64d1b4fc034c8fce241865c92))

## [0.8.5](https://github.com/pythonscad/pythonscad/compare/v0.8.4...v0.8.5) (2026-01-06)


### Bug Fixes

* resolve race condition in APT and YUM repository workflows ([#280](https://github.com/pythonscad/pythonscad/issues/280)) ([9690849](https://github.com/pythonscad/pythonscad/commit/969084929a32b87025452949fe7a66697d779911))

## [0.8.4](https://github.com/pythonscad/pythonscad/compare/v0.8.3...v0.8.4) (2026-01-05)


### Bug Fixes

* resolve RPM and Debian packaging workflow failures ([#278](https://github.com/pythonscad/pythonscad/issues/278)) ([bf4620a](https://github.com/pythonscad/pythonscad/commit/bf4620a6d4320bb710471a3a6a37ee2d56c61c00))

## [0.8.3](https://github.com/pythonscad/pythonscad/compare/v0.8.2...v0.8.3) (2026-01-05)


### Features

* add RPM package build system ([#274](https://github.com/pythonscad/pythonscad/issues/274)) ([dd59cab](https://github.com/pythonscad/pythonscad/commit/dd59cab59dcfc3e3e231da7d086adc1b05ccaab1))


### Bug Fixes

* macOS app bundle not launching due to missing permissions and code signing ([#271](https://github.com/pythonscad/pythonscad/issues/271)) ([b0e16c1](https://github.com/pythonscad/pythonscad/commit/b0e16c1fa5b3f305a12a47197d5a453f35e1cba5))

## [0.8.2](https://github.com/pythonscad/pythonscad/compare/v0.8.1...v0.8.2) (2026-01-02)


### Features

* add Debian package build system ([#268](https://github.com/pythonscad/pythonscad/issues/268)) ([13d7e93](https://github.com/pythonscad/pythonscad/commit/13d7e9373f988bab86f0e9ff822e0d8d4a7f0598))

## [0.8.1](https://github.com/pythonscad/pythonscad/compare/v0.8.0...v0.8.1) (2025-12-31)


### Bug Fixes

* add include-component-in-tag setting to maintain tag compatibility ([#266](https://github.com/pythonscad/pythonscad/issues/266)) ([9f92d99](https://github.com/pythonscad/pythonscad/commit/9f92d998f1109381707e40513fc3c7a3a883b4e1))
* change release trigger from published to created ([#256](https://github.com/pythonscad/pythonscad/issues/256)) ([ea76cb4](https://github.com/pythonscad/pythonscad/commit/ea76cb454cdad1e1c725234ba9aa7b972c281e7d))
* correct VERSION.txt which previously wasn't updated by Release Please ([#262](https://github.com/pythonscad/pythonscad/issues/262)) ([c75f75a](https://github.com/pythonscad/pythonscad/commit/c75f75a03c4a9ee3885d8e4a03b6098b6a9cceaf))
* prevent macOS release builds from triggering on pull requests ([#258](https://github.com/pythonscad/pythonscad/issues/258)) ([a45e9f4](https://github.com/pythonscad/pythonscad/commit/a45e9f49be39b38a24aa760485881907d417d62b))
* use config files for release-please to enable VERSION.txt updates ([#260](https://github.com/pythonscad/pythonscad/issues/260)) ([1916712](https://github.com/pythonscad/pythonscad/commit/1916712f2651edce4dc12b4014e9e08362cd0440))

## [0.8.0](https://github.com/pythonscad/pythonscad/compare/v0.7.2...v0.8.0) (2025-12-30)


### Features

* add macOS build and upload workflow ([#252](https://github.com/pythonscad/pythonscad/issues/252)) ([ad6f085](https://github.com/pythonscad/pythonscad/commit/ad6f085c9cbc27a9f2ef0f32a3313350636140a3))

## [0.7.2](https://github.com/pythonscad/pythonscad/compare/v0.7.1...v0.7.2) (2025-12-28)


### Bug Fixes

* configure release-please to update VERSION.txt and improve version detection ([#250](https://github.com/pythonscad/pythonscad/issues/250)) ([0771c10](https://github.com/pythonscad/pythonscad/commit/0771c108419051a49304463a303043597ef990ef))

## [0.7.1](https://github.com/pythonscad/pythonscad/compare/v0.7.0...v0.7.1) (2025-12-28)


### Bug Fixes

* version detection, release artifact detection ([#248](https://github.com/pythonscad/pythonscad/issues/248)) ([abf087c](https://github.com/pythonscad/pythonscad/commit/abf087cad9bb0218a7dcdf837db538105e4b7c36))

## [0.7.0](https://github.com/pythonscad/pythonscad/compare/v0.6.0...v0.7.0) (2025-12-28)


### Features

* add Windows binary distribution packaging ([#245](https://github.com/pythonscad/pythonscad/issues/245)) ([fedc2ef](https://github.com/pythonscad/pythonscad/commit/fedc2ef811524c9e6d3c06e57644459852ed844c))

## 0.6.0 (2025-12-23)


### Features

* add AUTO option for Qt5Gamepad with Qt6 compatibility check ([51ee33a](https://github.com/pythonscad/pythonscad/commit/51ee33a57b2c0ae1286ebc25eb6532d17d0d6efa))
* add icons to language selection menu in status bar ([cb69bc5](https://github.com/pythonscad/pythonscad/commit/cb69bc5d370b40994caf4ae86dbe8727cb032b0a))
* add language selector to status bar with manual override support ([3658cc6](https://github.com/pythonscad/pythonscad/commit/3658cc6c5ebd459ac3b0e23a1cb8cd1b91b6062e))
* add language-specific icons to editor tabs ([6fe2904](https://github.com/pythonscad/pythonscad/commit/6fe29041d6f3b67a94f1a2375660cbb0bfaeaa88))
* add position property to Python object interface ([be103e9](https://github.com/pythonscad/pythonscad/commit/be103e9e24c9dfa8394c2a1113709fef9551f67c))
* add Python wrapper module with operator overloads and install support ([b9898c4](https://github.com/pythonscad/pythonscad/commit/b9898c42cd4f9bd8e421fa33709f326e0cfbcbcf))
* add PythonSCAD application icons for stable and nightly builds ([cb2dde3](https://github.com/pythonscad/pythonscad/commit/cb2dde3c121e4008dec893d3e8694dd639622ea8))
* enable calling OpenSCAD functions from PythonSCAD via osuse() ([#233](https://github.com/pythonscad/pythonscad/issues/233)) ([be5d2f4](https://github.com/pythonscad/pythonscad/commit/be5d2f473b6082521f941087c5bde071b468f5fc))
* implement three-state CMake options for dependency handling ([2d99b55](https://github.com/pythonscad/pythonscad/commit/2d99b55304672291bb3d771f07bc3c31c02675e9))
* **macos:** bundle Python framework for portable distribution ([8a4cdf8](https://github.com/pythonscad/pythonscad/commit/8a4cdf89cfcad8382678785e2120f27bde9fcbb3))
* modernize AppImage build script and add automated workflow ([#239](https://github.com/pythonscad/pythonscad/issues/239)) ([b763d01](https://github.com/pythonscad/pythonscad/commit/b763d01275c125db2789fed4f569bec983b26d0b))


### Bug Fixes

* 68 and [#69](https://github.com/pythonscad/pythonscad/issues/69) ([cb3e05b](https://github.com/pythonscad/pythonscad/commit/cb3e05b917631a5202bd0cf5b1128693b11d2c6b))
* Adapt GitHub issue template for PythonSCAD ([a522546](https://github.com/pythonscad/pythonscad/commit/a52254683bfeefa76821dc53a6ff0c86d3af26af))
* add conditional install for lib3mf-dev and libqt5gamepad5-dev ([055ec4d](https://github.com/pythonscad/pythonscad/commit/055ec4da6a7ae6785c18f3403115c88fa666f079))
* Add ellipsis to python venv menu entries  as user action is required after clicking them ([142166b](https://github.com/pythonscad/pythonscad/commit/142166ba5a38ebb113351d0ff579d31ce8f64a78))
* add libfuse2 dependency and explicitly specify desktop file ([#243](https://github.com/pythonscad/pythonscad/issues/243)) ([eb7a7f8](https://github.com/pythonscad/pythonscad/commit/eb7a7f890bfd3aba250d46fe988fb74fc2654986))
* add missing functions to Python stub ([#238](https://github.com/pythonscad/pythonscad/issues/238)) ([7d02813](https://github.com/pythonscad/pythonscad/commit/7d028134e3cae8cf45b88a3090597a98ea448ad3))
* automatically download linuxdeploy in case it is not found ([#241](https://github.com/pythonscad/pythonscad/issues/241)) ([b15fd4d](https://github.com/pythonscad/pythonscad/commit/b15fd4d4715bbb1ebb0789f9568a8958e205246a))
* cmake: Correctly handle REQUIRED in FindLib3MF.cmake ([#6288](https://github.com/pythonscad/pythonscad/issues/6288)) ([dac4638](https://github.com/pythonscad/pythonscad/commit/dac4638afdcfb6d3f8555211a647defd9b116442))
* **cmake:** define EXECUTABLE_NAME before winconsole subdirectory ([e75de6f](https://github.com/pythonscad/pythonscad/commit/e75de6f8a207527d85a95085cd489ad9054bf6b0))
* Corrected gvim startup problems and setting to use gvim in preferences ([7b43b79](https://github.com/pythonscad/pythonscad/commit/7b43b790d429e0999d2bc1b0d0fdb9d01df73dcf))
* Disable manifold tests when ENABLE_MANIFOLD is OFF ([#6237](https://github.com/pythonscad/pythonscad/issues/6237)) ([60fa74a](https://github.com/pythonscad/pythonscad/commit/60fa74addddd49822bae67c48e8c477ca97d0e68))
* do not run tests requiring lib3mf if OpenSCAD was compiled without lib3mf ([14b69d9](https://github.com/pythonscad/pythonscad/commit/14b69d9dc4df7ec3b688ae44a35c7a0da6349e25))
* Do not run tests requiring libfive if it is not enabled ([6a43d46](https://github.com/pythonscad/pythonscad/commit/6a43d46e57d2310a87ae7b3ed56d82247cd42eae))
* Enable experimental features per default. ([7925af2](https://github.com/pythonscad/pythonscad/commit/7925af2335c7acb2b544250e85b88d68ccd97263))
* Exclude .git files from macOS app bundle ([#6180](https://github.com/pythonscad/pythonscad/issues/6180)) ([4c27c74](https://github.com/pythonscad/pythonscad/commit/4c27c746dba0027bdceb43cad02aa2fa2c8f43cf)), closes [#6179](https://github.com/pythonscad/pythonscad/issues/6179)
* guard manifold-specific code with ENABLE_MANIFOLD preprocessor directives ([10cd9c2](https://github.com/pythonscad/pythonscad/commit/10cd9c297b096495acd4436131a17842df9feb95))
* improve CMake test configuration logic and conditional compilation ([#6221](https://github.com/pythonscad/pythonscad/issues/6221)) ([5042c64](https://github.com/pythonscad/pythonscad/commit/5042c64dc9aa113e3e96b1d61d0dd595007b4ca7))
* improve size calculation by directly computing geometry bounds ([4febd3a](https://github.com/pythonscad/pythonscad/commit/4febd3a4c28acaf6cf5958096b065b00ccf176d9))
* invalid show datatype caused crash ([#226](https://github.com/pythonscad/pythonscad/issues/226)) ([9b11745](https://github.com/pythonscad/pythonscad/commit/9b117450b94e2d1f7bbf2d4617a4a4b4a7b3ba07))
* **macos:** add EIGEN_DONT_ALIGN to prevent memory corruption ([0ed2f6c](https://github.com/pythonscad/pythonscad/commit/0ed2f6cedce348c89d548d267882da94dea644cf))
* **macos:** create pythonscad-python symlink inside app bundle ([7e5a471](https://github.com/pythonscad/pythonscad/commit/7e5a4718d4ec4ec844eb64eb0141d0bf3af126cc))
* **macos:** use correct Python3 version variables in install_name_tool ([ff10f1f](https://github.com/pythonscad/pythonscad/commit/ff10f1fdee5271c0443d3404015cf271e89dbe69))
* make uni-get-dependencies.sh compatible with sh again. ([e948b2b](https://github.com/pythonscad/pythonscad/commit/e948b2be3221100aa928df8047909a2d3da80116))
* Name changes from OpenSCAD to PythonSCAD in user visible stringsvin CMakeLists.txt ([99e140f](https://github.com/pythonscad/pythonscad/commit/99e140f8cd81e6098d08128555fa98a7f011b990))
* Prevent auto-preview on startup when auto-reload is disabled ([#6137](https://github.com/pythonscad/pythonscad/issues/6137)) ([3a36cb1](https://github.com/pythonscad/pythonscad/commit/3a36cb171692212b7b4037bd6c588127d42bab2b))
* python module works again ([#229](https://github.com/pythonscad/pythonscad/issues/229)) ([4ed26e2](https://github.com/pythonscad/pythonscad/commit/4ed26e2d70a3111380dcc8476c88df47434cf11c))
* Re-add libcurl to uni-get-dependencies.sh ([84fa9b7](https://github.com/pythonscad/pythonscad/commit/84fa9b7d5d1894508be32348343f8fd90a7af429))
* refactor: use 'auto' for num_rings calculation in SphereNode::createGeometry ([d66917d](https://github.com/pythonscad/pythonscad/commit/d66917d45a92afa31579ee60978845544427359a))
* Remove generated files from git ([16b2fb4](https://github.com/pythonscad/pythonscad/commit/16b2fb46bf753a355142e4ae84d1609db338cb02))
* Remove generated files from git ([916a7b0](https://github.com/pythonscad/pythonscad/commit/916a7b02bc5a739db98789023d33d55375e6eb23))
* remove orphaned PROPERTIES DISABLED TRUE from CMakeLists.txt ([9f2abc5](https://github.com/pythonscad/pythonscad/commit/9f2abc5601ca111895b10939695c9077b7dc8d70))
* replace assert by LOG, no crash anymore ([a63801a](https://github.com/pythonscad/pythonscad/commit/a63801aa477cbd348d6d958ae7f8125d17576ede))
* replace assert by LOG, no crash anymore ([94e5d66](https://github.com/pythonscad/pythonscad/commit/94e5d66dc6265aaf2ee6ed545acde9a85b856918))
* Temporarily disable Linux build tests without marix as they need more extensive fixing first ([26a86fd](https://github.com/pythonscad/pythonscad/commit/26a86fd1bf8e813700cc9e141993cc2a85b2b0b3))
* trust unsaved Python files to prevent segfault after canceled Save-As ([4924770](https://github.com/pythonscad/pythonscad/commit/49247706efabda2d4c3284868881bb7e1fc57c6e))
* unwrap OpenSCADWrapper objects in function arguments ([56f15c2](https://github.com/pythonscad/pythonscad/commit/56f15c215a4b70abf9509b99b8886aece8af15a8))
* use downloaded linuxdeploy when system version not available ([#242](https://github.com/pythonscad/pythonscad/issues/242)) ([14cecda](https://github.com/pythonscad/pythonscad/commit/14cecda172ec2c2ad73adcb4596c6be67ed0a7a1))
* use Python3 FindPackage module instead of Python for consistency ([f5a0590](https://github.com/pythonscad/pythonscad/commit/f5a0590d99711fe38f3d573a267098aec9647c82))
* **windows:** add bsdiff dependency for libpython patch script ([f5ed3af](https://github.com/pythonscad/pythonscad/commit/f5ed3af78e987c184b715a8d9bacaf1b6719a040))
* **windows:** add Clipper2 include directory for OpenSCADPy on Windows ([731ab23](https://github.com/pythonscad/pythonscad/commit/731ab23709245606f1a02741a9f5dfec0ad5919e))
* **windows:** avoid 'Argument list too long' error in ar command ([ea709b6](https://github.com/pythonscad/pythonscad/commit/ea709b68c7a714a07f95b37179602239ef632bf0))
* **windows:** change winconsole to launch pythonscad.exe instead of openscad.exe ([ffdd506](https://github.com/pythonscad/pythonscad/commit/ffdd5062f16ede38d7a92f7ff1e13b3d6a191e1d))
* **windows:** copy pythonscad-python.exe instead of creating symlink ([5d7d898](https://github.com/pythonscad/pythonscad/commit/5d7d898e453cc0e1a7a8869142c09ca8c4e5c334))
* **windows:** install bsdiff using pacman instead of pacboy ([a9ca6f5](https://github.com/pythonscad/pythonscad/commit/a9ca6f5fa0305167b8de49cd2fad4afa01bc52a7))
* **windows:** remove redundant tar extraction step ([b49ee3a](https://github.com/pythonscad/pythonscad/commit/b49ee3a36a166f22f916ea3ccad86a060f28feed))
* **windows:** replace unzip/unzstd with bsdtar for MSYS2 compatibility ([9a7a255](https://github.com/pythonscad/pythonscad/commit/9a7a255d0238fda805f6109223165eeccd933f2b))
* **windows:** use bsdiff4 from pip instead of system bsdiff ([d8b581f](https://github.com/pythonscad/pythonscad/commit/d8b581ffb86c2f3c49ab08cde0ee4dc39eaf6ed9))
* **windows:** use CURL_LIBRARIES from find_package on Windows ([872f933](https://github.com/pythonscad/pythonscad/commit/872f933fe883adf9c81722fbf62659cad1999343))
* **windows:** wrap custom commands in bash for MSYS2 compatibility ([b7d50ec](https://github.com/pythonscad/pythonscad/commit/b7d50ecf3ee1e59dea4aeaa57f767e9fa56b5e2d))


### Miscellaneous Chores

* set version to 0.6.0 ([#236](https://github.com/pythonscad/pythonscad/issues/236)) ([7410b97](https://github.com/pythonscad/pythonscad/commit/7410b97ce8f718ea0460a2ae1eee844626e190ba))

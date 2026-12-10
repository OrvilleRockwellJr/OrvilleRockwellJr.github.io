# AAI 6600 course artifact: guided diffusion for Cas9 guide design

Flagship model: a diffusion denoiser that generates SpCas9 guide sequences (30-mers: 4 context, 20 protospacer, NGG PAM, 3), steered by a five-head efficiency classifier that also ranks the finished candidates. A held-out judge on different features scores every result.

Reproduce (node only, from the `diffusion-design` folder):

    node course-6600/reproduce_guides.js 150   # about 4 minutes; writes course-6600/results/guides_eval.json
    node parity.js                              # browser engine vs PyTorch reference

Eight pre-written test cases with pass rules fixed before running; six pass and two fail (guidance alone loses to generate-then-rank; the trust gate does not help on guides). Guidance strengths 4, 8 and 16 are all evaluated, because those are the three the Studio offers (8 is the default). The Studio ranks guides by the steering classifier and uses the held-out judge only as an audit. Details, charts and the expected-versus-observed table: `index.html`.

Known issue: `node parity.js` reports 4 failures in the small-molecule decoder check (also on the unmodified main branch). The guide-model checks pass. The molecule decoder is the secondary support layer.

`support-molecules/` holds the secondary small-molecule support layer (classifier, ranking, fingerprint generator, and a scoring-head ablation that did not beat the existing rule). It is not the subject of this artifact.

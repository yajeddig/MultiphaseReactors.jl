# TODO

## Translation to English

The repository language is English. Two sets of files, imported as provided, are still
partly in French:

- [ ] `data/experiments/*/donnees/*.csv`: name of the directory, names of the files,
      names of the columns (`serie`, `t_jour`, `valeur`, `unite`, `statut`), names of the
      series and values of `statut`. The configurations of the examples and the tests
      read these names: translating them changes those files too.
- [ ] `tools/digitization/*.py` and `tools/digitization/configs/*.py`: comments and
      messages.

Done: `data/experiments/README.md` and the free text of the two `metadata.yaml`. The keys
of their block `observation_uncertainty`, read by the package, are unchanged.

The specification, [`docs/SPEC_V3.md`](docs/SPEC_V3.md), is published in French and is
not to be translated.

## Digitization tools

- [x] Control overlays (digitized points drawn over the original figures of the
      articles): they reproduce figures of the articles and are not distributed, and
      neither are the images extracted from the articles.

## References

- [ ] Eight references of [`docs/src/references.md`](docs/src/references.md) have their
      reading state "Not recorded": Palandri and Kharaka (2004), Blanc et al. (2012),
      Baron and Palmer (1996), Helgeson (1969), Hamer and Wu (1972), Saltelli et al.
      (2010), Jansen (1999), Lawson and Hanson (1974). Check each against the source and
      write how it was read.

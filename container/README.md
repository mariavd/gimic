# Apptainer Container

This is guide on [Apptainer](https://apptainer.org/) container use for Gimic.

## Building Container

Build container

```bash
cd  "gimic folder"
apptainer build --fakeroot gimic.sif container/gimic-apptainer.def
```

**Note**, you need to be in gimic folder or the build will faill. Apptainer does not support relative paths to definition file, yet, so this is important!

## Using Container

Container file is an executable by on its own and
is equivalent to `gimic` command.

```bash
gimic.sif gimic.inp > gimic.out
```

All commands can be called with `apptainer exec gimic.sif <command>` calls, e.g.

```bash
apptainer exec gimic.sif gimic gimic.inp > gimic.out
apptainer exec gimic.sif gimic-prepare --mode 3d
```

This includes all executables that are located in

- `build/bin/`
- `jobscripts/`
- `tools/`

For mode detailed ways to call Gimic from the container refer
to [Apptainer documentation](https://apptainer.org/docs/user/main/quick_start.html).

### Submitting Jobs Does Not Work From the Container

`gimic-prepare --slurm --submit` calls `sbatch`, which the container cannot
reach. Run the calculations directly instead (without `--slurm`), for example
inside a batch job that starts the container. The same holds for the old
script names with `cluster` in them, such as `current-profile-cluster.sh`,
which now call `gimic-prepare --slurm`.

## Aliases for Gimic Commands

Consider also adding aliases, to make calling Gimic from the container easier, e.g.

```bash
alias gimic="path_to/gimic.sif"
alias gimic-prepare="apptainer exec path_to/gimic.sif gimic-prepare"
# etc.
```
## Containerised conda (CSC Tykky)

`tykky/` has an example conda environment (`gimic.yml`) and build script
(`post-install.txt`) for clusters where conda runs inside a container,
such as CSC's Tykky on Roihu. See "Clusters with containerised conda" in
`doc/installation.rst` for the procedure, including the `--python-shebang`
option that makes the `gimic` launcher work outside the container.

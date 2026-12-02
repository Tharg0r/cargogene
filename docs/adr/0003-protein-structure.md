# 0003. Local protein structure viewing

## Status

Proposed.

## Decision

Use `mmcif-model` and `mmcif-cif` to read PDB and PDBx/mmCIF files. Keep the
source model number, chain label, author chain, author residue number, and
insertion code. Use the label sequence position to map an atom to the
polymer sequence. Use the reported polymer sequence to map to the open
protein. When a file gives only observed residues, link a position if its
first and last possible sequence matches agree. Leave other positions
unmapped. Keep structure and reference positions separate.

Keep the parser and the surface operation independent of GPUI. Supply the
same structure bytes to the parser for local files and public entries. Apply
file, atom, assembly, and surface limits. Load and prepare a scene in a
background job. A view can cancel when the user changes model, assembly, or
surface options.

Use a GPUI canvas for 3D views. The canvas draws the backbone, deposited
secondary structure, atoms, and solvent-accessible surface points. Use the
MIT-licensed MolFrame implementation of Shrake–Rupley with a 1.4 Å probe
and the selected Bondi radius table. The legend identifies the radius
source. Use model confidence only when the file identifies the metric or
when the coordinates come from an AlphaFold asset. Keep the PAE matrix
separate from the atomic model.

Use the native canvas across desktop platforms. An embedded Mol* viewer would
supply more rendering modes. It would also require a web runtime and a
selection bridge. The available GPUI web view does not support native
Wayland and has platform limits for overlays.

## Consequences

The viewer works with local files offline. Experimental and predicted models
can share the same structure view. A model with an ambiguous sequence map can
still open. The viewer shows its mapped coverage so the user can see which
residues can share a selection.

The GPUI canvas uses depth ordering for shapes. Very large structures can
need a chain selection for atom and surface views. The accessible surface is
a sampled view. The viewer does not estimate an area from the displayed
samples.

#!/usr/bin/env python3
"""
Extract k-points from Quantum ESPRESSO pw.x input or data-file-schema.xml.
"""

import argparse
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np


def _xml_vector(parent, name):
    text = parent.findtext(f'{{*}}{name}', default='')
    fields = text.split()
    if len(fields) != 3:
        raise ValueError(f"Expected three coordinates in {name}")
    vector = [float(x) for x in fields]
    if not np.isfinite(vector).all():
        raise ValueError(f"Non-finite coordinates in {name}")
    return vector


def _read_pw_xml(path):
    """Keep the order of the eigenvalues, including symmetry reduction."""
    root = ET.parse(path).getroot()
    lattice = root.find('{*}output/{*}basis_set/{*}reciprocal_lattice')
    bands = root.find('{*}output/{*}band_structure')
    if lattice is None or bands is None:
        raise ValueError(f"Missing reciprocal_lattice or band_structure in {path}")

    basis = np.array([_xml_vector(lattice, name) for name in ('b1', 'b2', 'b3')])
    points = [_xml_vector(ks, 'k_point') for ks in bands.findall('{*}ks_energies')]
    nks = bands.findtext('{*}nks')
    if not points or (nks is not None and len(points) != int(nks)):
        raise ValueError(f"Found {len(points)} k-points for nks={nks} in {path}")

    # QE writes both the k-points and reciprocal vectors in units of 2*pi/alat.
    # Each row satisfies k_cartesian = k_crystal @ basis.
    try:
        return np.linalg.solve(basis.T, np.asarray(points).T).T, 'crystal'
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"Singular reciprocal lattice in {path}") from exc


def _automatic_grid(filepath):
    from ase.io.espresso import read_fortran_namelist

    with filepath.open() as stream:
        namelists, _ = read_fortran_namelist(stream)
    control = namelists.get('control', {})
    prefix = control.get('prefix', 'pwscf')
    outdir = Path(control.get('outdir', '.'))
    xml = filepath.parent / outdir / f'{prefix}.save' / 'data-file-schema.xml'
    if not xml.is_file():
        raise FileNotFoundError(
            f"K_POINTS automatic requires the pw.x output. Expected {xml}. "
            "If the run directory differs, pass data-file-schema.xml directly."
        )
    return _read_pw_xml(xml)


def extract_kpoints_from_pwin(filepath, output_format='txt'):
    """
    Extract k-points from a pw.x input file or the saved XML output.
    
    Parameters
    ----------
    filepath : str or Path
        Path to the pw.x input or data-file-schema.xml. Automatic grids
        use the XML in outdir/prefix.save relative to the input file.
    output_format : str
        Output format: 'txt' (plain text), 'numpy' (npy file), or 'list' (Python list)
    
    Returns
    -------
    kpoints : np.ndarray
        Array of shape (nk, 3) containing k-point coordinates
    kpoints_type : str
        Type of k-points ('crystal' for XML, otherwise the explicit card type).
    """
    filepath = Path(filepath)
    
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")

    if filepath.suffix.lower() == '.xml':
        return _read_pw_xml(filepath)
    
    with open(filepath, 'r') as f:
        lines = f.readlines()
    
    # Find K_POINTS card
    kpoints_line_idx = None
    kpoints_type = None
    
    for i, line in enumerate(lines):
        if line.strip().upper().startswith('K_POINTS'):
            kpoints_line_idx = i
            # Extract k-points type (crystal, tpiba, etc.)
            option = line.strip()[len('K_POINTS'):].partition('!')[0].strip(' {}()\t')
            kpoints_type = option.lower() or 'tpiba'
            if kpoints_type == 'automatic':
                return _automatic_grid(filepath)
            break
    
    if kpoints_line_idx is None:
        raise ValueError("K_POINTS card not found in input file")
    
    # Next line should contain number of k-points
    nk_line = lines[kpoints_line_idx + 1].strip()
    try:
        nk = int(nk_line.split()[0])
    except (ValueError, IndexError):
        raise ValueError(f"Could not parse number of k-points from line: {nk_line}")
    
    # Extract k-points (first 3 columns only)
    kpoints = []
    for i in range(nk):
        line_idx = kpoints_line_idx + 2 + i
        if line_idx >= len(lines):
            raise ValueError(f"Expected {nk} k-points but file ended early")
        
        line = lines[line_idx].strip()
        if not line or line.startswith('!') or line.startswith('#'):
            continue
        
        parts = line.split()
        if len(parts) < 3:
            raise ValueError(f"Line {line_idx + 1} does not contain at least 3 k-point coordinates: {line}")
        
        # Take only first 3 columns (kx, ky, kz)
        kx, ky, kz = float(parts[0]), float(parts[1]), float(parts[2])
        kpoints.append([kx, ky, kz])
    
    kpoints = np.array(kpoints)
    
    if len(kpoints) != nk:
        raise ValueError(f"Expected {nk} k-points but found {len(kpoints)}")
    
    return kpoints, kpoints_type


def save_kpoints(kpoints, output_path, format='txt'):
    """
    Save k-points to file.
    
    Parameters
    ----------
    kpoints : np.ndarray
        Array of k-points
    output_path : str or Path
        Output file path
    format : str
        Output format: 'txt', 'numpy', or 'python'
    """
    output_path = Path(output_path)
    
    if format == 'txt':
        np.savetxt(output_path, kpoints, fmt='%16.8f')
        print(f"K-points saved to: {output_path}")
    
    elif format == 'numpy':
        np.save(output_path, kpoints)
        print(f"K-points saved to: {output_path}")
    
    elif format == 'python':
        with open(output_path, 'w') as f:
            f.write("kpoints = [\n")
            for kpt in kpoints:
                f.write(f"    [{kpt[0]:.8f}, {kpt[1]:.8f}, {kpt[2]:.8f}],\n")
            f.write("]\n")
        print(f"K-points saved to: {output_path}")
    
    else:
        raise ValueError(f"Unknown format: {format}")


def main():
    """Command-line interface."""
    parser = argparse.ArgumentParser(
        description="Extract k-points from Quantum ESPRESSO pw.x input files",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Extract k-points to text file
  python extract_kpoints.py pwnscf.in -o kpoints.txt
  
  # Extract to numpy array
  python extract_kpoints.py pwnscf.in -o kpoints.npy -f numpy
  
  # Extract to Python list format
  python extract_kpoints.py pwnscf.in -o kpoints.py -f python
  
  # Print to stdout
  python extract_kpoints.py pwnscf.in
        """
    )
    
    parser.add_argument(
        'input_file',
        type=str,
        help="Path to pw.x input file or data-file-schema.xml"
    )
    
    parser.add_argument(
        '-o', '--output',
        type=str,
        default=None,
        help="Output file path (if not specified, prints to stdout)"
    )
    
    parser.add_argument(
        '-f', '--format',
        type=str,
        choices=['txt', 'numpy', 'python'],
        default='txt',
        help="Output format: txt (default), numpy (.npy), or python (list)"
    )
    
    parser.add_argument(
        '-v', '--verbose',
        action='store_true',
        help="Verbose output"
    )
    
    args = parser.parse_args()
    
    try:
        # Extract k-points
        kpoints, kpoints_type = extract_kpoints_from_pwin(args.input_file)
        
        if args.verbose:
            print(f"K-points type: {kpoints_type}")
            print(f"Number of k-points: {len(kpoints)}")
        
        # Save or print
        if args.output:
            save_kpoints(kpoints, args.output, format=args.format)
        else:
            # Print to stdout
            print(f"# K-points extracted from: {args.input_file}")
            print(f"# Type: {kpoints_type}")
            print(f"# Number of k-points: {len(kpoints)}")
            for i, kpt in enumerate(kpoints):
                print(f"{kpt[0]:16.8f}  {kpt[1]:16.8f}  {kpt[2]:16.8f}")
    
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()

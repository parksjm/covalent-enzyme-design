set -e
        rsync -rt --safe-links --checksum \
            --exclude='**/columns/***' --exclude='**/*hessian*' \
            --exclude='**/*Hessian*' --exclude='**/private/***' \
            --include='/README.md' --include='/coordinate_probe_*.in' \
            --include='/coordinate_probe_*.log' --include='/coordinate_probe_*.pdb' \
            --include='/manifest.json' --include='/path.dcd' --include='/path.parm7' \
            --include='/qm_indices.json' --include='/view_path.vmd' \
            --include='/view_all_samples.vmd' --include='/selection_manifest.json' \
            --include='/write_topology.in' --include='/write_topology.log' \
            --include='/write_trajectory.in' --include='/write_trajectory.log' \
            --include='/SHA256SUMS.txt' --exclude='*' \
            "$movie_source/" "$movie_destination/"

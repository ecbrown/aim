;; Copyright (C) 2026 Eric C. Brown

(use-modules (guix packages)
             (guix gexp)
             (guix build-system cmake)
             ((guix licenses) #:prefix license:)
             (gnu packages maths)
             (gnu packages texinfo)
             (ice-9 ftw)
             (srfi srfi-13))

(define-public aim
  (package
    (name "aim")
    (version "1.0.0")
    (source
     (local-file
      "../../"
      (string-append "aim-" version)
      #:recursive? #t
      #:select?
      (lambda (file stat)
        (let ((base (basename file)))
          (not
           (and (eq? (stat:type stat) 'directory)
                (or (string=? base ".git")
                    (string=? base "upload")
                    (string=? base "build")
                    (string=? base "result")
                    (string-prefix? "build-" base))))))))
    (build-system cmake-build-system)
    (arguments
     (list
      #:build-type "Release"
      #:tests? #f
      #:parallel-build? #t
      #:configure-flags
      #~(list "-DCMAKE_C_STANDARD=17"
              "-DAIM_USE_CCACHE=OFF"
              "-DAIM_ISO_ONLY=OFF"
              "-DAIM_ENABLE_HDF5=ON"
              "-DAIM_USE_SYSTEM_BLAS=ON"
              "-DAIM_PREFER_MKL=OFF"
              "-DAIM_BLAS_INT=AUTO"
              "-DAIM_ENABLE_OPENMP=ON"
              "-DAIM_FETCH_LAPACK=OFF"
              "-DAIM_ENABLE_MANUAL=OFF"
              "-DAIM_ENABLE_NOTCURSES=OFF"
              "-DAIM_ENABLE_WASM=OFF"
              "-DAIM_ENABLE_GTAGS=OFF"
              "-DAIM_QC_ALL=OFF")
      #:phases
      #~(modify-phases %standard-phases
          (replace 'build
            (lambda* (#:key parallel-build? #:allow-other-keys)
              (invoke "cmake" "--build" "."
                      "--parallel"
                      (if parallel-build?
                          (number->string (parallel-job-count))
                          "1")
                      "--target" "aim_cli" "aim_static" "aim_hosted_bundle"))))))
    (native-inputs (list texinfo))
    (inputs (list hdf5 openblas))
    (home-page "https://ecbrown.github.io/aim/")
    (synopsis "Atoms in Molecules topology and zero-flux basin integration")
    (description
     "AIM provides Atoms in Molecules topology and zero-flux basin integration,
with shared and static libraries, a command-line interface, and HDF5 support.")
    (license (list license:expat license:cc-by-4.0))))

aim

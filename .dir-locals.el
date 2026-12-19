;;; Emacs directory-local settings for aim (ISO C17, clangd/Eglot, etags)
;;; Copyright (C) 2026 Eric C. Brown

((c-mode
  . ((c-basic-offset . 4)
     (indent-tabs-mode . nil)
     (tab-width . 4)
     (eval . (let* ((root (locate-dominating-file default-directory ".dir-locals.el"))
                    (build (expand-file-name "build-dev" root))
                    (quoted (shell-quote-argument build)))
               (setq-local tags-file-name (expand-file-name "TAGS" root))
               (setq-local compile-command
                           (format "cmake --build %s && ctest --test-dir %s -L quick --output-on-failure"
                                   quoted quoted))
               (when (require 'eglot nil t)
                 (setq-local eglot-server-programs
                             (cons (list 'c-mode "clangd" (concat "--compile-commands-dir=" build))
                                   eglot-server-programs))))))))

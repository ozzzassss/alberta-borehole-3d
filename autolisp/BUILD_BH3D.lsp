;;; BUILD_BH3D.lsp - borehole tools for plain AutoCAD or Civil 3D. Load with APPLOAD.
;;; BH3D               true cylinders + collar labels from csv\borehole_3d_intervals.csv
;;; MAKE_STRATA_SOLID  one 3D solid from a stratum's TOP and BASE 3D faces
;;; BH_PICK_SECTION    pick a section line; rerun 03_build_dxf.py to draw it
;;; BH_3VIEW           model-space "Three: Left" viewports
(vl-load-com)
;; Repository folder with forward slashes and a trailing slash, e.g. "C:/work/alberta-borehole-3d/"
(or *bh-root* (setq *bh-root* (getstring T "\nRepository folder, ending in /: ")))
(setq *bh-colors*
  '(("FILL" 120 120 120) ("TOPSOIL" 85 55 30) ("TILL" 170 120 70) ("DIAMICTON" 205 160 110) ("CLAY" 70 130 180)
    ("SILT" 150 200 150) ("SAND" 245 215 90) ("GRAVEL" 240 140 40) ("SHALE" 90 100 110) ("SILTSTONE" 140 150 120)
    ("SANDSTONE" 225 190 120) ("CARBONATE" 110 190 220) ("EVAPORITE" 230 150 200) ("BEDROCK" 60 60 60) ("NO_DATA" 255 255 255)))

(defun bh-split (s / p out)
  (while (setq p (vl-string-search "," s)) (setq out (cons (substr s 1 p) out) s (substr s (+ p 2))))
  (reverse (cons s out)))

(defun bh-layer (name code / c)
  (if (not (tblsearch "LAYER" name))
    (progn (setq c (cdr (assoc code *bh-colors*)))
      (entmakex (append (list '(0 . "LAYER") '(100 . "AcDbSymbolTableRecord") '(100 . "AcDbLayerTableRecord") (cons 2 name) '(70 . 0))
        (if c (list (cons 420 (+ (* 65536 (car c)) (* 256 (cadr c)) (caddr c)))))))))
  name)

(defun bh-real (msg def / v) (if (setq v (getreal (strcat "\n" msg " <" (rtos def 2 1) ">: "))) v def))

(defun c:BH3D (/ ve r f h row ms x y zt zb o n last)
  (setq ve (bh-real "Vertical exaggeration" 5.0) r (bh-real "Cylinder radius" 60.0) n 0
        f (strcat *bh-root* "csv/borehole_3d_intervals.csv") h (open f "r")
        ms (vla-get-modelspace (vla-get-activedocument (vlax-get-acad-object))))
  (if (not h) (progn (princ (strcat "\nCannot open " f)) (exit)))
  (read-line h)
  (while (setq row (read-line h))
    (setq row (bh-split row) x (atof (nth 2 row)) y (atof (nth 3 row)) zt (* ve (atof (nth 4 row))) zb (* ve (atof (nth 5 row))))
    (if (> (- zt zb) 1e-6)
      (progn (setq o (vla-addcylinder ms (vlax-3d-point x y (/ (+ zt zb) 2)) r (- zt zb)))
        (vla-put-layer o (bh-layer (strcat "04_BH_3D_CYLINDERS_" (nth 1 row)) (nth 1 row))) (setq n (1+ n))))
    (if (/= (car row) last)
      (progn (setq last (car row))
        (vla-put-layer (vla-addtext ms last (vlax-3d-point (+ x (* 1.5 r)) y zt) r) (bh-layer "02_BH_LABELS" nil)))))
  (close h) (princ (strcat "\n" (itoa n) " cylinders created.")) (princ))

(defun bh-prism (lay dep / ss i e0 e out)
  ;; Extrude every 3D face on a layer straight down, then union the pieces.
  (if (setq ss (ssget "_X" (list '(0 . "3DFACE") (cons 8 lay))))
    (progn (setq i 0 out (ssadd))
      (repeat (sslength ss)
        (setq e0 (entlast))
        (command "_.EXTRUDE" (ssname ss i) "" "_D" "_non" "0,0,0" "_non" (list 0.0 0.0 (- dep)))
        (if (not (eq e0 (setq e (entlast)))) (ssadd e out))
        (setq i (1+ i)))
      (if (> (sslength out) 1) (command "_.UNION" out ""))
      (princ (strcat "\n" lay ": " (itoa (sslength out)) " of " (itoa (sslength ss)) " faces extruded"))
      (if (> (sslength out) 0) (ssname out 0)))))

(defun c:MAKE_STRATA_SOLID (/ code dep a b old)
  (setq code (strcase (getstring "\nGeology code, e.g. SAND: ")))
  ;; The depth must exceed the unit's thickest point times the vertical exaggeration.
  (setq dep (bh-real "Extrusion depth" 100.0) old (mapcar 'getvar '("CMDECHO" "OSMODE" "DELOBJ")))
  (mapcar 'setvar '("CMDECHO" "OSMODE" "DELOBJ") '(0 0 0))
  (command "_.UNDO" "_BEGIN")
  (setq a (bh-prism (strcat "05_STRATA_SURFACES_" code "_TOP") dep) b (bh-prism (strcat "05_STRATA_SURFACES_" code "_BASE") dep))
  (if (and a b)
    (progn (command "_.SUBTRACT" a "" b "")
      (if (entget a) (progn (vla-put-layer (vlax-ename->vla-object a) (bh-layer (strcat "08_LSP_SOLID_" code) code))
        (princ (strcat "\nSolid volume (drawing units, includes vertical exaggeration): " (rtos (vla-get-volume (vlax-ename->vla-object a)) 2 0))))))
    (princ "\nTop or base faces not found for that code."))
  (command "_.UNDO" "_END")
  (mapcar 'setvar '("CMDECHO" "OSMODE" "DELOBJ") old) (princ))

(defun c:BH_PICK_SECTION (/ p pts h)
  (setq p (getpoint "\nSection start: "))
  (while p (setq pts (cons p pts) p (getpoint p "\nNext point, Enter to finish: ")))
  (if (> (length pts) 1)
    (progn (setq h (open (strcat *bh-root* "csv/section_line.csv") "w"))
      (foreach q (reverse pts) (write-line (strcat (rtos (car q) 2 2) "," (rtos (cadr q) 2 2)) h))
      (close h) (princ "\nSaved. Run scripts/03_build_dxf.py to draw the new section."))) (princ))

(defun c:BH_3VIEW () (setvar "TILEMODE" 1) (command "_.-VPORTS" "3" "_L") (princ))
(princ "\nLoaded: BH3D, MAKE_STRATA_SOLID, BH_PICK_SECTION, BH_3VIEW") (princ)

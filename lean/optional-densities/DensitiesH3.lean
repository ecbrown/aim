/- Copyright (C) 2026 Eric Brown -/
/-
H3+ (equilateral to ten digits, side 1.65 bohr) in RHF/STO-3G: the density of the rounded rational model in `Data/H3.lean` (the certified object, not the
exact molecule). Complete critical points, basin partition and Poincare-Hopf, every hypothesis discharged.
Assembled by the script mk.py; the subdivision tree comes from the untrusted generator gen.py.
-/
import AimProofs.DensitiesComplete
import AimProofs.DensitiesDataH3
import AimProofs.DensitiesH3Tree0
import AimProofs.DensitiesH3Tree1
import AimProofs.DensitiesH3Tree2
import AimProofs.DensitiesH3Tree3
import AimProofs.DensitiesH3Tree4
import AimProofs.DensitiesH3Tree5
import AimProofs.DensitiesH3Tree6
import AimProofs.DensitiesH3Tree7
import AimProofs.DensitiesH3Tree8
import AimProofs.DensitiesH3Tree9
import AimProofs.DensitiesH3Tree10
import AimProofs.DensitiesH3Tree11
import AimProofs.DensitiesH3Tree12
import AimProofs.DensitiesH3Tree13
import AimProofs.DensitiesH3Tree14
import AimProofs.DensitiesH3Tree15
import AimProofs.DensitiesH3Tree16
import AimProofs.DensitiesH3Tree17
import AimProofs.DensitiesH3Tree18

open MeasureTheory Set Filter

namespace AimProofs.Densities.H3

open AimProofs.Certify

def t9 : Tree 3 := .split 0 (-40273/250000) t10 t11

theorem ok9 : model.field.checkTree boxes ⟨![-399791/1000000, -7471/10000, 0], ![77607/1000000, -7671/20000, 0]⟩ t9 = true :=
  model.field.checkTree_split (hi := ![-40273/250000, -7671/20000, 0]) (lo := ![-40273/250000, -7471/10000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok10 ok11

def t19 : Tree 3 := .split 0 (-883067/4000000) t20 t21

theorem ok19 : model.field.checkTree boxes ⟨![-560883/2000000, -8871/80000, 0], ![-40273/250000, -1/50, 0]⟩ t19 = true :=
  model.field.checkTree_split (hi := ![-883067/4000000, -1/50, 0]) (lo := ![-883067/4000000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok20 ok21

def t17 : Tree 3 := .split 1 (-8871/80000) t18 t19

theorem ok17 : model.field.checkTree boxes ⟨![-560883/2000000, -8071/40000, 0], ![-40273/250000, -1/50, 0]⟩ t17 = true :=
  model.field.checkTree_split (hi := ![-40273/250000, -8871/80000, 0]) (lo := ![-560883/2000000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok18 ok19

def t15 : Tree 3 := .split 0 (-560883/2000000) t16 t17

theorem ok15 : model.field.checkTree boxes ⟨![-399791/1000000, -8071/40000, 0], ![-40273/250000, -1/50, 0]⟩ t15 = true :=
  model.field.checkTree_split (hi := ![-560883/2000000, -1/50, 0]) (lo := ![-560883/2000000, -8071/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok16 ok17

def t13 : Tree 3 := .split 1 (-8071/40000) t14 t15

theorem ok13 : model.field.checkTree boxes ⟨![-399791/1000000, -7671/20000, 0], ![-40273/250000, -1/50, 0]⟩ t13 = true :=
  model.field.checkTree_split (hi := ![-40273/250000, -8071/40000, 0]) (lo := ![-399791/1000000, -8071/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok14 ok15

def t23 : Tree 3 := .split 0 (-16697/400000) t24 t25

theorem ok23 : model.field.checkTree boxes ⟨![-40273/250000, -7671/20000, 0], ![77607/1000000, -8071/40000, 0]⟩ t23 = true :=
  model.field.checkTree_split (hi := ![-16697/400000, -8071/40000, 0]) (lo := ![-16697/400000, -7671/20000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok24 ok25

def t29 : Tree 3 := .split 0 (-405669/4000000) t30 t31

theorem ok29 : model.field.checkTree boxes ⟨![-40273/250000, -8871/80000, 0], ![-16697/400000, -1/50, 0]⟩ t29 = true :=
  model.field.checkTree_split (hi := ![-405669/4000000, -1/50, 0]) (lo := ![-405669/4000000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok30 ok31

def t27 : Tree 3 := .split 1 (-8871/80000) t28 t29

theorem ok27 : model.field.checkTree boxes ⟨![-40273/250000, -8071/40000, 0], ![-16697/400000, -1/50, 0]⟩ t27 = true :=
  model.field.checkTree_split (hi := ![-16697/400000, -8871/80000, 0]) (lo := ![-40273/250000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok28 ok29

def t39 : Tree 3 := .split 1 (-8551/64000) t40 t41

theorem ok39 : model.field.checkTree boxes ⟨![382157/8000000, -25013/160000, 0], ![77607/1000000, -8871/80000, 0]⟩ t39 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -8551/64000, 0]) (lo := ![382157/8000000, -8551/64000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok40 ok41

def t37 : Tree 3 := .split 0 (382157/8000000) t38 t39

theorem ok37 : model.field.checkTree boxes ⟨![71729/4000000, -25013/160000, 0], ![77607/1000000, -8871/80000, 0]⟩ t37 = true :=
  model.field.checkTree_split (hi := ![382157/8000000, -8871/80000, 0]) (lo := ![382157/8000000, -25013/160000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok38 ok39

def t35 : Tree 3 := .split 1 (-25013/160000) t36 t37

theorem ok35 : model.field.checkTree boxes ⟨![71729/4000000, -8071/40000, 0], ![77607/1000000, -8871/80000, 0]⟩ t35 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -25013/160000, 0]) (lo := ![71729/4000000, -25013/160000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok36 ok37

def t33 : Tree 3 := .split 0 (71729/4000000) t34 t35

theorem ok33 : model.field.checkTree boxes ⟨![-16697/400000, -8071/40000, 0], ![77607/1000000, -8871/80000, 0]⟩ t33 = true :=
  model.field.checkTree_split (hi := ![71729/4000000, -8871/80000, 0]) (lo := ![71729/4000000, -8071/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok34 ok35

def t43 : Tree 3 := .split 1 (-10471/160000) t44 t45

theorem ok43 : model.field.checkTree boxes ⟨![-16697/400000, -8871/80000, 0], ![71729/4000000, -1/50, 0]⟩ t43 = true :=
  model.field.checkTree_split (hi := ![71729/4000000, -10471/160000, 0]) (lo := ![-16697/400000, -10471/160000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok44 ok45

def t46 : Tree 3 := .split 1 (-10471/160000) t47 t48

theorem ok46 : model.field.checkTree boxes ⟨![71729/4000000, -8871/80000, 0], ![77607/1000000, -1/50, 0]⟩ t46 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -10471/160000, 0]) (lo := ![71729/4000000, -10471/160000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok47 ok48

def t42 : Tree 3 := .split 0 (71729/4000000) t43 t46

theorem ok42 : model.field.checkTree boxes ⟨![-16697/400000, -8871/80000, 0], ![77607/1000000, -1/50, 0]⟩ t42 = true :=
  model.field.checkTree_split (hi := ![71729/4000000, -1/50, 0]) (lo := ![71729/4000000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok43 ok46

def t32 : Tree 3 := .split 1 (-8871/80000) t33 t42

theorem ok32 : model.field.checkTree boxes ⟨![-16697/400000, -8071/40000, 0], ![77607/1000000, -1/50, 0]⟩ t32 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -8871/80000, 0]) (lo := ![-16697/400000, -8871/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok33 ok42

def t26 : Tree 3 := .split 0 (-16697/400000) t27 t32

theorem ok26 : model.field.checkTree boxes ⟨![-40273/250000, -8071/40000, 0], ![77607/1000000, -1/50, 0]⟩ t26 = true :=
  model.field.checkTree_split (hi := ![-16697/400000, -1/50, 0]) (lo := ![-16697/400000, -8071/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok27 ok32

def t22 : Tree 3 := .split 1 (-8071/40000) t23 t26

theorem ok22 : model.field.checkTree boxes ⟨![-40273/250000, -7671/20000, 0], ![77607/1000000, -1/50, 0]⟩ t22 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -8071/40000, 0]) (lo := ![-40273/250000, -8071/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok23 ok26

def t12 : Tree 3 := .split 0 (-40273/250000) t13 t22

theorem ok12 : model.field.checkTree boxes ⟨![-399791/1000000, -7671/20000, 0], ![77607/1000000, -1/50, 0]⟩ t12 = true :=
  model.field.checkTree_split (hi := ![-40273/250000, -1/50, 0]) (lo := ![-40273/250000, -7671/20000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok13 ok22

def t8 : Tree 3 := .split 1 (-7671/20000) t9 t12

theorem ok8 : model.field.checkTree boxes ⟨![-399791/1000000, -7471/10000, 0], ![77607/1000000, -1/50, 0]⟩ t8 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -7671/20000, 0]) (lo := ![-399791/1000000, -7671/20000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok9 ok12

def t6 : Tree 3 := .split 0 (-399791/1000000) t7 t8

theorem ok6 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -7471/10000, 0], ![77607/1000000, -1/50, 0]⟩ t6 = true :=
  model.field.checkTree_split (hi := ![-399791/1000000, -1/50, 0]) (lo := ![-399791/1000000, -7471/10000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok7 ok8

def t4 : Tree 3 := .split 1 (-7471/10000) t5 t6

theorem ok4 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -33/40, 0], ![77607/1000000, -1/50, 0]⟩ t4 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -7471/10000, 0]) (lo := ![-4763139721/10000000000, -7471/10000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok5 ok6

def t62 : Tree 3 := .split 0 (16327/160000) t63 t64

theorem ok62 : model.field.checkTree boxes ⟨![77607/1000000, -601041/3200000, 0], ![252961/2000000, -145347/1000000, 0]⟩ t62 = true :=
  model.field.checkTree_split (hi := ![16327/160000, -145347/1000000, 0]) (lo := ![16327/160000, -601041/3200000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok63 ok64

def t60 : Tree 3 := .split 1 (-601041/3200000) t61 t62

theorem ok60 : model.field.checkTree boxes ⟨![77607/1000000, -1842429/8000000, 0], ![252961/2000000, -145347/1000000, 0]⟩ t60 = true :=
  model.field.checkTree_split (hi := ![252961/2000000, -601041/3200000, 0]) (lo := ![77607/1000000, -601041/3200000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok61 ok62

def t59 : Tree 3 := .split 0 (252961/2000000) t60 t65

theorem ok59 : model.field.checkTree boxes ⟨![77607/1000000, -1842429/8000000, 0], ![87677/500000, -145347/1000000, 0]⟩ t59 = true :=
  model.field.checkTree_split (hi := ![252961/2000000, -145347/1000000, 0]) (lo := ![252961/2000000, -1842429/8000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok60 ok65

def t57 : Tree 3 := .split 1 (-1842429/8000000) t58 t59

theorem ok57 : model.field.checkTree boxes ⟨![77607/1000000, -1261041/4000000, 0], ![87677/500000, -145347/1000000, 0]⟩ t57 = true :=
  model.field.checkTree_split (hi := ![87677/500000, -1842429/8000000, 0]) (lo := ![77607/1000000, -1842429/8000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok58 ok59

def t56 : Tree 3 := .split 0 (87677/500000) t57 t66

theorem ok56 : model.field.checkTree boxes ⟨![77607/1000000, -1261041/4000000, 0], ![273101/1000000, -145347/1000000, 0]⟩ t56 = true :=
  model.field.checkTree_split (hi := ![87677/500000, -145347/1000000, 0]) (lo := ![87677/500000, -1261041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok57 ok66

def t54 : Tree 3 := .split 1 (-1261041/4000000) t55 t56

theorem ok54 : model.field.checkTree boxes ⟨![77607/1000000, -970347/2000000, 0], ![273101/1000000, -145347/1000000, 0]⟩ t54 = true :=
  model.field.checkTree_split (hi := ![273101/1000000, -1261041/4000000, 0]) (lo := ![77607/1000000, -1261041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok55 ok56

def t53 : Tree 3 := .split 0 (273101/1000000) t54 t67

theorem ok53 : model.field.checkTree boxes ⟨![77607/1000000, -970347/2000000, 0], ![93719/200000, -145347/1000000, 0]⟩ t53 = true :=
  model.field.checkTree_split (hi := ![273101/1000000, -145347/1000000, 0]) (lo := ![273101/1000000, -970347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok54 ok67

def t51 : Tree 3 := .split 1 (-970347/2000000) t52 t53

theorem ok51 : model.field.checkTree boxes ⟨![77607/1000000, -33/40, 0], ![93719/200000, -145347/1000000, 0]⟩ t51 = true :=
  model.field.checkTree_split (hi := ![93719/200000, -970347/2000000, 0]) (lo := ![77607/1000000, -970347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok52 ok53

def t50 : Tree 3 := .split 0 (93719/200000) t51 t68

theorem ok50 : model.field.checkTree boxes ⟨![77607/1000000, -33/40, 0], ![859583/1000000, -145347/1000000, 0]⟩ t50 = true :=
  model.field.checkTree_split (hi := ![93719/200000, -145347/1000000, 0]) (lo := ![93719/200000, -33/40, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok51 ok68

def t77 : Tree 3 := .split 0 (16327/160000) t78 t79

theorem ok77 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![252961/2000000, -432041/4000000, 0]⟩ t77 = true :=
  model.field.checkTree_split (hi := ![16327/160000, -432041/4000000, 0]) (lo := ![16327/160000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok78 ok79

def t76 : Tree 3 := .split 1 (-432041/4000000) t77 t80

theorem ok76 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![252961/2000000, -157347/2000000, 0]⟩ t76 = true :=
  model.field.checkTree_split (hi := ![252961/2000000, -432041/4000000, 0]) (lo := ![77607/1000000, -432041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok77 ok80

def t75 : Tree 3 := .split 0 (252961/2000000) t76 t81

theorem ok75 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![87677/500000, -157347/2000000, 0]⟩ t75 = true :=
  model.field.checkTree_split (hi := ![252961/2000000, -157347/2000000, 0]) (lo := ![252961/2000000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok76 ok81

def t74 : Tree 3 := .split 1 (-157347/2000000) t75 t82

theorem ok74 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![87677/500000, -1/50, 0]⟩ t74 = true :=
  model.field.checkTree_split (hi := ![87677/500000, -157347/2000000, 0]) (lo := ![77607/1000000, -157347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok75 ok82

def t73 : Tree 3 := .split 0 (87677/500000) t74 t83

theorem ok73 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![273101/1000000, -1/50, 0]⟩ t73 = true :=
  model.field.checkTree_split (hi := ![87677/500000, -1/50, 0]) (lo := ![87677/500000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok74 ok83

def t72 : Tree 3 := .split 0 (273101/1000000) t73 t84

theorem ok72 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![93719/200000, -1/50, 0]⟩ t72 = true :=
  model.field.checkTree_split (hi := ![273101/1000000, -1/50, 0]) (lo := ![273101/1000000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok73 ok84

def t71 : Tree 3 := .split 0 (93719/200000) t72 t85

theorem ok71 : model.field.checkTree boxes ⟨![77607/1000000, -137347/1000000, 0], ![859583/1000000, -1/50, 0]⟩ t71 = true :=
  model.field.checkTree_split (hi := ![93719/200000, -1/50, 0]) (lo := ![93719/200000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok72 ok85

def t69 : Tree 3 := .split 1 (-137347/1000000) t70 t71

theorem ok69 : model.field.checkTree boxes ⟨![77607/1000000, -145347/1000000, 0], ![859583/1000000, -1/50, 0]⟩ t69 = true :=
  model.field.checkTree_split (hi := ![859583/1000000, -137347/1000000, 0]) (lo := ![77607/1000000, -137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok70 ok71

def t49 : Tree 3 := .split 1 (-145347/1000000) t50 t69

theorem ok49 : model.field.checkTree boxes ⟨![77607/1000000, -33/40, 0], ![859583/1000000, -1/50, 0]⟩ t49 = true :=
  model.field.checkTree_split (hi := ![859583/1000000, -145347/1000000, 0]) (lo := ![77607/1000000, -145347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok50 ok69

def t3 : Tree 3 := .split 0 (77607/1000000) t4 t49

theorem ok3 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -33/40, 0], ![859583/1000000, -1/50, 0]⟩ t3 = true :=
  model.field.checkTree_split (hi := ![77607/1000000, -1/50, 0]) (lo := ![77607/1000000, -33/40, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok4 ok49

def t89 : Tree 3 := .split 0 (-25146148047/80000000000) t90 t91

theorem ok89 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/50, 0], ![-6093589163/40000000000, -1/250, 0]⟩ t89 = true :=
  model.field.checkTree_split (hi := ![-25146148047/80000000000, -1/250, 0]) (lo := ![-25146148047/80000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok90 ok91

def t95 : Tree 3 := .split 0 (-9871804141/320000000000) t96 t97

theorem ok95 : model.field.checkTree boxes ⟨![-11415386931/160000000000, -1/50, 0], ![154358279/16000000000, -1/250, 0]⟩ t95 = true :=
  model.field.checkTree_split (hi := ![-9871804141/320000000000, -1/250, 0]) (lo := ![-9871804141/320000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok96 ok97

def t93 : Tree 3 := .split 0 (-11415386931/160000000000) t94 t95

theorem ok93 : model.field.checkTree boxes ⟨![-6093589163/40000000000, -1/50, 0], ![154358279/16000000000, -1/250, 0]⟩ t93 = true :=
  model.field.checkTree_split (hi := ![-11415386931/160000000000, -1/250, 0]) (lo := ![-11415386931/160000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok94 ok95

def t92 : Tree 3 := .split 0 (154358279/16000000000) t93 t98

theorem ok92 : model.field.checkTree boxes ⟨![-6093589163/40000000000, -1/50, 0], ![3432690279/20000000000, -1/250, 0]⟩ t92 = true :=
  model.field.checkTree_split (hi := ![154358279/16000000000, -1/250, 0]) (lo := ![154358279/16000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok93 ok98

def t88 : Tree 3 := .split 0 (-6093589163/40000000000) t89 t92

theorem ok88 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/50, 0], ![3432690279/20000000000, -1/250, 0]⟩ t88 = true :=
  model.field.checkTree_split (hi := ![-6093589163/40000000000, -1/250, 0]) (lo := ![-6093589163/40000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok89 ok92

def t87 : Tree 3 := .split 0 (3432690279/20000000000) t88 t99

theorem ok87 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/50, 0], ![819583/1000000, -1/250, 0]⟩ t87 = true :=
  model.field.checkTree_split (hi := ![3432690279/20000000000, -1/250, 0]) (lo := ![3432690279/20000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok88 ok99

def t86 : Tree 3 := .split 0 (819583/1000000) t87 t100

theorem ok86 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/50, 0], ![859583/1000000, -1/250, 0]⟩ t86 = true :=
  model.field.checkTree_split (hi := ![819583/1000000, -1/250, 0]) (lo := ![819583/1000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok87 ok100

def t2 : Tree 3 := .split 1 (-1/50) t3 t86

theorem ok2 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -33/40, 0], ![859583/1000000, -1/250, 0]⟩ t2 = true :=
  model.field.checkTree_split (hi := ![859583/1000000, -1/50, 0]) (lo := ![-4763139721/10000000000, -1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok3 ok86

def t1 : Tree 3 := .split 0 (859583/1000000) t2 t101

theorem ok1 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -33/40, 0], ![4763139721/5000000000, -1/250, 0]⟩ t1 = true :=
  model.field.checkTree_split (hi := ![859583/1000000, -1/250, 0]) (lo := ![859583/1000000, -33/40, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok2 ok101

def t107 : Tree 3 := .split 0 (-6435279721/20000000000) t108 t109

theorem ok107 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![-83607/500000, 1/250, 0]⟩ t107 = true :=
  model.field.checkTree_split (hi := ![-6435279721/20000000000, 1/250, 0]) (lo := ![-6435279721/20000000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok108 ok109

def t106 : Tree 3 := .split 0 (-83607/500000) t107 t110

theorem ok106 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![-79607/500000, 1/250, 0]⟩ t106 = true :=
  model.field.checkTree_split (hi := ![-83607/500000, 1/250, 0]) (lo := ![-83607/500000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok107 ok110

def t119 : Tree 3 := .split 0 (-15908119721/80000000000) t120 t121

theorem ok119 : model.field.checkTree boxes ⟨![-9539559721/40000000000, 1/250, 0], ![-79607/500000, 7671/160000, 0]⟩ t119 = true :=
  model.field.checkTree_split (hi := ![-15908119721/80000000000, 7671/160000, 0]) (lo := ![-15908119721/80000000000, 1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok120 ok121

def t118 : Tree 3 := .split 1 (7671/160000) t119 t122

theorem ok118 : model.field.checkTree boxes ⟨![-9539559721/40000000000, 1/250, 0], ![-79607/500000, 7351/80000, 0]⟩ t118 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7671/160000, 0]) (lo := ![-9539559721/40000000000, 7671/160000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok119 ok122

def t116 : Tree 3 := .split 0 (-9539559721/40000000000) t117 t118

theorem ok116 : model.field.checkTree boxes ⟨![-6355279721/20000000000, 1/250, 0], ![-79607/500000, 7351/80000, 0]⟩ t116 = true :=
  model.field.checkTree_split (hi := ![-9539559721/40000000000, 7351/80000, 0]) (lo := ![-9539559721/40000000000, 1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok117 ok118

def t115 : Tree 3 := .split 1 (7351/80000) t116 t123

theorem ok115 : model.field.checkTree boxes ⟨![-6355279721/20000000000, 1/250, 0], ![-79607/500000, 7191/40000, 0]⟩ t115 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7351/80000, 0]) (lo := ![-6355279721/20000000000, 7351/80000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok116 ok123

def t113 : Tree 3 := .split 0 (-6355279721/20000000000) t114 t115

theorem ok113 : model.field.checkTree boxes ⟨![-4763139721/10000000000, 1/250, 0], ![-79607/500000, 7191/40000, 0]⟩ t113 = true :=
  model.field.checkTree_split (hi := ![-6355279721/20000000000, 7191/40000, 0]) (lo := ![-6355279721/20000000000, 1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok114 ok115

def t112 : Tree 3 := .split 1 (7191/40000) t113 t124

theorem ok112 : model.field.checkTree boxes ⟨![-4763139721/10000000000, 1/250, 0], ![-79607/500000, 7111/20000, 0]⟩ t112 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7191/40000, 0]) (lo := ![-4763139721/10000000000, 7191/40000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok113 ok124

def t111 : Tree 3 := .split 1 (7111/20000) t112 t125

theorem ok111 : model.field.checkTree boxes ⟨![-4763139721/10000000000, 1/250, 0], ![-79607/500000, 7071/10000, 0]⟩ t111 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7111/20000, 0]) (lo := ![-4763139721/10000000000, 7111/20000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok112 ok125

def t105 : Tree 3 := .split 1 (1/250) t106 t111

theorem ok105 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![-79607/500000, 7071/10000, 0]⟩ t105 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 1/250, 0]) (lo := ![-4763139721/10000000000, 1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok106 ok111

def t104 : Tree 3 := .split 1 (7071/10000) t105 t126

theorem ok104 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![-79607/500000, 7471/10000, 0]⟩ t104 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7071/10000, 0]) (lo := ![-4763139721/10000000000, 7071/10000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok105 ok126

def t103 : Tree 3 := .split 1 (7471/10000) t104 t127

theorem ok103 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![-79607/500000, 33/40, 0]⟩ t103 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 7471/10000, 0]) (lo := ![-4763139721/10000000000, 7471/10000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok104 ok127

def t133 : Tree 3 := .split 1 (125347/4000000) t134 t135

theorem ok133 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![-240821/2000000, 133347/2000000, 0]⟩ t133 = true :=
  model.field.checkTree_split (hi := ![-240821/2000000, 125347/4000000, 0]) (lo := ![-79607/500000, 125347/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok134 ok135

def t132 : Tree 3 := .split 0 (-240821/2000000) t133 t136

theorem ok132 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![-81607/1000000, 133347/2000000, 0]⟩ t132 = true :=
  model.field.checkTree_split (hi := ![-240821/2000000, 133347/2000000, 0]) (lo := ![-240821/2000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok133 ok136

def t131 : Tree 3 := .split 1 (133347/2000000) t132 t137

theorem ok131 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![-81607/1000000, 137347/1000000, 0]⟩ t131 = true :=
  model.field.checkTree_split (hi := ![-81607/1000000, 133347/2000000, 0]) (lo := ![-79607/500000, 133347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok132 ok137

def t141 : Tree 3 := .split 1 (125347/4000000) t142 t143

theorem ok141 : model.field.checkTree boxes ⟨![-85607/2000000, -1/250, 0], ![-1/250, 133347/2000000, 0]⟩ t141 = true :=
  model.field.checkTree_split (hi := ![-1/250, 125347/4000000, 0]) (lo := ![-85607/2000000, 125347/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok142 ok143

def t139 : Tree 3 := .split 0 (-85607/2000000) t140 t141

theorem ok139 : model.field.checkTree boxes ⟨![-81607/1000000, -1/250, 0], ![-1/250, 133347/2000000, 0]⟩ t139 = true :=
  model.field.checkTree_split (hi := ![-85607/2000000, 133347/2000000, 0]) (lo := ![-85607/2000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok140 ok141

def t138 : Tree 3 := .split 1 (133347/2000000) t139 t144

theorem ok138 : model.field.checkTree boxes ⟨![-81607/1000000, -1/250, 0], ![-1/250, 137347/1000000, 0]⟩ t138 = true :=
  model.field.checkTree_split (hi := ![-1/250, 133347/2000000, 0]) (lo := ![-81607/1000000, 133347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok139 ok144

def t130 : Tree 3 := .split 0 (-81607/1000000) t131 t138

theorem ok130 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![-1/250, 137347/1000000, 0]⟩ t130 = true :=
  model.field.checkTree_split (hi := ![-81607/1000000, 137347/1000000, 0]) (lo := ![-81607/1000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok131 ok138

def t153 : Tree 3 := .split 0 (879583/16000000) t154 t155

theorem ok153 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![847583/8000000, 1/50, 0]⟩ t153 = true :=
  model.field.checkTree_split (hi := ![879583/16000000, 1/50, 0]) (lo := ![879583/16000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok154 ok155

def t152 : Tree 3 := .split 0 (847583/8000000) t153 t156

theorem ok152 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![831583/4000000, 1/50, 0]⟩ t152 = true :=
  model.field.checkTree_split (hi := ![847583/8000000, 1/50, 0]) (lo := ![847583/8000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok153 ok156

def t151 : Tree 3 := .split 0 (831583/4000000) t152 t157

theorem ok151 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![823583/2000000, 1/50, 0]⟩ t151 = true :=
  model.field.checkTree_split (hi := ![831583/4000000, 1/50, 0]) (lo := ![831583/4000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok152 ok157

def t150 : Tree 3 := .split 0 (823583/2000000) t151 t158

theorem ok150 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![819583/1000000, 1/50, 0]⟩ t150 = true :=
  model.field.checkTree_split (hi := ![823583/2000000, 1/50, 0]) (lo := ![823583/2000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok151 ok158

def t149 : Tree 3 := .split 0 (819583/1000000) t150 t159

theorem ok149 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![859583/1000000, 1/50, 0]⟩ t149 = true :=
  model.field.checkTree_split (hi := ![819583/1000000, 1/50, 0]) (lo := ![819583/1000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok150 ok159

def t148 : Tree 3 := .split 0 (859583/1000000) t149 t160

theorem ok148 : model.field.checkTree boxes ⟨![1/250, -1/250, 0], ![4763139721/5000000000, 1/50, 0]⟩ t148 = true :=
  model.field.checkTree_split (hi := ![859583/1000000, 1/50, 0]) (lo := ![859583/1000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok149 ok160

def t146 : Tree 3 := .split 0 (1/250) t147 t148

theorem ok146 : model.field.checkTree boxes ⟨![-1/250, -1/250, 0], ![4763139721/5000000000, 1/50, 0]⟩ t146 = true :=
  model.field.checkTree_split (hi := ![1/250, 1/50, 0]) (lo := ![1/250, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok147 ok148

def t166 : Tree 3 := .split 0 (4143139721/160000000000) t167 t168

theorem ok166 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4463139721/80000000000, 157347/2000000, 0]⟩ t166 = true :=
  model.field.checkTree_split (hi := ![4143139721/160000000000, 157347/2000000, 0]) (lo := ![4143139721/160000000000, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok167 ok168

def t165 : Tree 3 := .split 1 (157347/2000000) t166 t169

theorem ok165 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4463139721/80000000000, 137347/1000000, 0]⟩ t165 = true :=
  model.field.checkTree_split (hi := ![4463139721/80000000000, 157347/2000000, 0]) (lo := ![-1/250, 157347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok166 ok169

def t173 : Tree 3 := .split 1 (432041/4000000) t174 t175

theorem ok173 : model.field.checkTree boxes ⟨![4463139721/80000000000, 157347/2000000, 0], ![13709419163/160000000000, 137347/1000000, 0]⟩ t173 = true :=
  model.field.checkTree_split (hi := ![13709419163/160000000000, 432041/4000000, 0]) (lo := ![4463139721/80000000000, 432041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok174 ok175

def t172 : Tree 3 := .split 0 (13709419163/160000000000) t173 t176

theorem ok172 : model.field.checkTree boxes ⟨![4463139721/80000000000, 157347/2000000, 0], ![4623139721/40000000000, 137347/1000000, 0]⟩ t172 = true :=
  model.field.checkTree_split (hi := ![13709419163/160000000000, 137347/1000000, 0]) (lo := ![13709419163/160000000000, 157347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok173 ok176

def t170 : Tree 3 := .split 1 (157347/2000000) t171 t172

theorem ok170 : model.field.checkTree boxes ⟨![4463139721/80000000000, 1/50, 0], ![4623139721/40000000000, 137347/1000000, 0]⟩ t170 = true :=
  model.field.checkTree_split (hi := ![4623139721/40000000000, 157347/2000000, 0]) (lo := ![4463139721/80000000000, 157347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok171 ok172

def t164 : Tree 3 := .split 0 (4463139721/80000000000) t165 t170

theorem ok164 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4623139721/40000000000, 137347/1000000, 0]⟩ t164 = true :=
  model.field.checkTree_split (hi := ![4463139721/80000000000, 137347/1000000, 0]) (lo := ![4463139721/80000000000, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok165 ok170

def t163 : Tree 3 := .split 0 (4623139721/40000000000) t164 t177

theorem ok163 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4703139721/20000000000, 137347/1000000, 0]⟩ t163 = true :=
  model.field.checkTree_split (hi := ![4623139721/40000000000, 137347/1000000, 0]) (lo := ![4623139721/40000000000, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok164 ok177

def t162 : Tree 3 := .split 0 (4703139721/20000000000) t163 t178

theorem ok162 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4743139721/10000000000, 137347/1000000, 0]⟩ t162 = true :=
  model.field.checkTree_split (hi := ![4703139721/20000000000, 137347/1000000, 0]) (lo := ![4703139721/20000000000, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok163 ok178

def t161 : Tree 3 := .split 0 (4743139721/10000000000) t162 t179

theorem ok161 : model.field.checkTree boxes ⟨![-1/250, 1/50, 0], ![4763139721/5000000000, 137347/1000000, 0]⟩ t161 = true :=
  model.field.checkTree_split (hi := ![4743139721/10000000000, 137347/1000000, 0]) (lo := ![4743139721/10000000000, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok162 ok179

def t145 : Tree 3 := .split 1 (1/50) t146 t161

theorem ok145 : model.field.checkTree boxes ⟨![-1/250, -1/250, 0], ![4763139721/5000000000, 137347/1000000, 0]⟩ t145 = true :=
  model.field.checkTree_split (hi := ![4763139721/5000000000, 1/50, 0]) (lo := ![-1/250, 1/50, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok146 ok161

def t129 : Tree 3 := .split 0 (-1/250) t130 t145

theorem ok129 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![4763139721/5000000000, 137347/1000000, 0]⟩ t129 = true :=
  model.field.checkTree_split (hi := ![-1/250, 137347/1000000, 0]) (lo := ![-1/250, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok130 ok145

def t193 : Tree 3 := .split 1 (5330757/32000000) t194 t195

theorem ok193 : model.field.checkTree boxes ⟨![88007/1600000, 145347/1000000, 0], ![85607/1000000, 601041/3200000, 0]⟩ t193 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 5330757/32000000, 0]) (lo := ![88007/1600000, 5330757/32000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok194 ok195

def t191 : Tree 3 := .split 0 (88007/1600000) t192 t193

theorem ok191 : model.field.checkTree boxes ⟨![97607/4000000, 145347/1000000, 0], ![85607/1000000, 601041/3200000, 0]⟩ t191 = true :=
  model.field.checkTree_split (hi := ![88007/1600000, 601041/3200000, 0]) (lo := ![88007/1600000, 145347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok192 ok193

def t190 : Tree 3 := .split 1 (601041/3200000) t191 t196

theorem ok190 : model.field.checkTree boxes ⟨![97607/4000000, 145347/1000000, 0], ![85607/1000000, 1842429/8000000, 0]⟩ t190 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 601041/3200000, 0]) (lo := ![97607/4000000, 601041/3200000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok191 ok196

def t188 : Tree 3 := .split 0 (97607/4000000) t189 t190

theorem ok188 : model.field.checkTree boxes ⟨![-73607/2000000, 145347/1000000, 0], ![85607/1000000, 1842429/8000000, 0]⟩ t188 = true :=
  model.field.checkTree_split (hi := ![97607/4000000, 1842429/8000000, 0]) (lo := ![97607/4000000, 145347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok189 ok190

def t187 : Tree 3 := .split 1 (1842429/8000000) t188 t197

theorem ok187 : model.field.checkTree boxes ⟨![-73607/2000000, 145347/1000000, 0], ![85607/1000000, 1261041/4000000, 0]⟩ t187 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 1842429/8000000, 0]) (lo := ![-73607/2000000, 1842429/8000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok188 ok197

def t185 : Tree 3 := .split 0 (-73607/2000000) t186 t187

theorem ok185 : model.field.checkTree boxes ⟨![-79607/500000, 145347/1000000, 0], ![85607/1000000, 1261041/4000000, 0]⟩ t185 = true :=
  model.field.checkTree_split (hi := ![-73607/2000000, 1261041/4000000, 0]) (lo := ![-73607/2000000, 145347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok186 ok187

def t184 : Tree 3 := .split 1 (1261041/4000000) t185 t198

theorem ok184 : model.field.checkTree boxes ⟨![-79607/500000, 145347/1000000, 0], ![85607/1000000, 970347/2000000, 0]⟩ t184 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 1261041/4000000, 0]) (lo := ![-79607/500000, 1261041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok185 ok198

def t183 : Tree 3 := .split 1 (970347/2000000) t184 t199

theorem ok183 : model.field.checkTree boxes ⟨![-79607/500000, 145347/1000000, 0], ![85607/1000000, 33/40, 0]⟩ t183 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 970347/2000000, 0]) (lo := ![-79607/500000, 970347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok184 ok199

def t181 : Tree 3 := .split 1 (145347/1000000) t182 t183

theorem ok181 : model.field.checkTree boxes ⟨![-79607/500000, 137347/1000000, 0], ![85607/1000000, 33/40, 0]⟩ t181 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 145347/1000000, 0]) (lo := ![-79607/500000, 145347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok182 ok183

def t208 : Tree 3 := .split 0 (18032224721/160000000000) t209 t210

theorem ok208 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![11183664721/80000000000, 577041/3200000, 0]⟩ t208 = true :=
  model.field.checkTree_split (hi := ![18032224721/160000000000, 577041/3200000, 0]) (lo := ![18032224721/160000000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok209 ok210

def t207 : Tree 3 := .split 1 (577041/3200000) t208 t211

theorem ok207 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![11183664721/80000000000, 1786429/8000000, 0]⟩ t207 = true :=
  model.field.checkTree_split (hi := ![11183664721/80000000000, 577041/3200000, 0]) (lo := ![85607/1000000, 577041/3200000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok208 ok211

def t206 : Tree 3 := .split 0 (11183664721/80000000000) t207 t212

theorem ok206 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![7759384721/40000000000, 1786429/8000000, 0]⟩ t206 = true :=
  model.field.checkTree_split (hi := ![11183664721/80000000000, 1786429/8000000, 0]) (lo := ![11183664721/80000000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok207 ok212

def t205 : Tree 3 := .split 1 (1786429/8000000) t206 t213

theorem ok205 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![7759384721/40000000000, 1237041/4000000, 0]⟩ t205 = true :=
  model.field.checkTree_split (hi := ![7759384721/40000000000, 1786429/8000000, 0]) (lo := ![85607/1000000, 1786429/8000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok206 ok213

def t204 : Tree 3 := .split 0 (7759384721/40000000000) t205 t214

theorem ok204 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![6047244721/20000000000, 1237041/4000000, 0]⟩ t204 = true :=
  model.field.checkTree_split (hi := ![7759384721/40000000000, 1237041/4000000, 0]) (lo := ![7759384721/40000000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok205 ok214

def t203 : Tree 3 := .split 1 (1237041/4000000) t204 t215

theorem ok203 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![6047244721/20000000000, 962347/2000000, 0]⟩ t203 = true :=
  model.field.checkTree_split (hi := ![6047244721/20000000000, 1237041/4000000, 0]) (lo := ![85607/1000000, 1237041/4000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok204 ok215

def t202 : Tree 3 := .split 0 (6047244721/20000000000) t203 t216

theorem ok202 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![5191174721/10000000000, 962347/2000000, 0]⟩ t202 = true :=
  model.field.checkTree_split (hi := ![6047244721/20000000000, 962347/2000000, 0]) (lo := ![6047244721/20000000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok203 ok216

def t201 : Tree 3 := .split 1 (962347/2000000) t202 t217

theorem ok201 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![5191174721/10000000000, 33/40, 0]⟩ t201 = true :=
  model.field.checkTree_split (hi := ![5191174721/10000000000, 962347/2000000, 0]) (lo := ![85607/1000000, 962347/2000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok202 ok217

def t200 : Tree 3 := .split 0 (5191174721/10000000000) t201 t218

theorem ok200 : model.field.checkTree boxes ⟨![85607/1000000, 137347/1000000, 0], ![4763139721/5000000000, 33/40, 0]⟩ t200 = true :=
  model.field.checkTree_split (hi := ![5191174721/10000000000, 33/40, 0]) (lo := ![5191174721/10000000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok201 ok218

def t180 : Tree 3 := .split 0 (85607/1000000) t181 t200

theorem ok180 : model.field.checkTree boxes ⟨![-79607/500000, 137347/1000000, 0], ![4763139721/5000000000, 33/40, 0]⟩ t180 = true :=
  model.field.checkTree_split (hi := ![85607/1000000, 33/40, 0]) (lo := ![85607/1000000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok181 ok200

def t128 : Tree 3 := .split 1 (137347/1000000) t129 t180

theorem ok128 : model.field.checkTree boxes ⟨![-79607/500000, -1/250, 0], ![4763139721/5000000000, 33/40, 0]⟩ t128 = true :=
  model.field.checkTree_split (hi := ![4763139721/5000000000, 137347/1000000, 0]) (lo := ![-79607/500000, 137347/1000000, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok129 ok180

def t102 : Tree 3 := .split 0 (-79607/500000) t103 t128

theorem ok102 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -1/250, 0], ![4763139721/5000000000, 33/40, 0]⟩ t102 = true :=
  model.field.checkTree_split (hi := ![-79607/500000, 33/40, 0]) (lo := ![-79607/500000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok103 ok128

def t0 : Tree 3 := .split 1 (-1/250) t1 t102

theorem ok0 : model.field.checkTree boxes ⟨![-4763139721/10000000000, -33/40, 0], ![4763139721/5000000000, 33/40, 0]⟩ t0 = true :=
  model.field.checkTree_split (hi := ![4763139721/5000000000, -1/250, 0]) (lo := ![-4763139721/10000000000, -1/250, 0])
    (by funext i; fin_cases i <;> rfl) (by funext i; fin_cases i <;> rfl) ok1 ok102


/-- The certificate: the box containing all centres, the isolating boxes and the tree. -/
def cert : Cert := ⟨⟨![-4763139721/10000000000, -33/40, 0], ![4763139721/5000000000, 33/40, 0]⟩, boxes, t0⟩

theorem positiveS_accepted : model.checkPositiveS cert 1 = true := by
  unfold QOrbitals.checkPositiveS; decide +kernel

theorem boxes_accepted : model.field.checkBoxes cert.ks = true := by decide +kernel

theorem tree_accepted : model.field.checkTree cert.ks cert.domain cert.tree = true := ok0

theorem types_accepted : model.checkTypes cert = true := by decide +kernel

/-- The numbers of negative eigenvalues the checker reads, box by box. -/
theorem types_read : (List.ofFn fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k)) =
    [3, 3, 3, 2, 2, 2, 1] := by decide +kernel

/-- **H3+ (equilateral to ten digits, side 1.65 bohr), end to end.** The density is positive everywhere, satisfies register F7, and one accepted
certificate gives its complete topology. -/
theorem topology :
    (∀ x, 0 < model.toReal.rho x) ∧ Topo.InwardAtInfinity (n := 2) (Topo.grad model.toReal.rho) ∧
    ∃ z, model.Topology cert z :=
  (model.topology_of_positiveS cert 1 positiveS_accepted boxes_accepted tree_accepted types_accepted).2

/-- There are exactly 7 critical points on all of space: 3 maxima, 3 bond points, 1 ring points
and no cage point. -/
theorem census :
    ∃ S : Finset (Fin 3 → ℝ), (∀ x, fderiv ℝ model.toReal.rho x = 0 ↔ x ∈ S) ∧ S.card = 7 ∧
      Topo.countType (n := 2) model.toReal.rho S 3 = 3 ∧
      Topo.countType (n := 2) model.toReal.rho S 2 = 3 ∧
      Topo.countType (n := 2) model.toReal.rho S 1 = 1 ∧
      Topo.countType (n := 2) model.toReal.rho S 0 = 0 := by
  obtain ⟨-, -, z, t⟩ := topology
  have count : ∀ j, (Finset.univ.filter fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k) = j).card =
      ((List.ofFn fun k : Fin cert.ks.length => model.field.neg (cert.ks.get k)).filter (· = j)).length := by
    intro j
    exact card_filter_eq_length_filter_ofFn _ j
  refine ⟨Finset.univ.image z, fun x => ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [t.complete]
    simp
  · rw [Finset.card_image_of_injective _ t.injective, Finset.card_univ, Fintype.card_fin]
    rfl
  all_goals rw [t.count, count, types_read]; rfl

end AimProofs.Densities.H3

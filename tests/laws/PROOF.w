%/include ../../../wombat/wlib/wombat.wh
%/include LAWS.wh
# tests/laws/PROOF.w -- Complete Zero-Hole Proofs Discharging tests/laws/LAWS.wh
#
# Verified by:
#   ../wombat/build/wombat_c -I wlib verify-laws ../wombat/wlib tests/laws

`dimAddZeroLeft : ∀%{ Nat`n =>> Prop : dimAddNat(zero, n) =% n } =
  toForAll% { Nat`n =>> (dimAddNat(zero, n) =% n) :
    {% apply Nat.addNat %}
    @(dimAddNat(zero, n) =% n)
  };

`dimAddSuccLeft : ∀%{ Nat`k * Nat`n =>> Prop : dimAddNat(succ k, n) =% succ(dimAddNat(k, n)) } =
  toForAll% { Nat`k * Nat`n =>> (dimAddNat(succ k, n) =% succ(dimAddNat(k, n))) :
    {% apply Nat.addNat %}
    @(dimAddNat(succ k, n) =% succ(dimAddNat(k, n)))
  };

`proofDimAddZeroRight : DimAddZeroRight% = (
  `P = { Nat`n =>> Prop : dimAddNat(n, zero) =% n };
  `base : P(zero) = dimAddZeroLeft.at(zero);
  `step = toForAll% { Nat`k =>> (P(k) Implies% P(succ k)) :
    toImplies% { P(k)`ih =>> P(succ k) :
      dimAddSuccLeft.at(k, zero).trans(ih.bothSides(succ))
    }
  };
  Nat.induct.at(P).given(base and% step)
);

`proofDimAddAssoc : DimAddAssoc% = (
  `P = { Nat`x =>> Prop :
    ∀%{ Nat`y * Nat`z =>> Prop : dimAddNat(x, dimAddNat(y, z)) =% dimAddNat(dimAddNat(x, y), z) }
  };

  `base : P(zero) = toForAll% { Nat`y * Nat`z =>> (dimAddNat(zero, dimAddNat(y, z)) =% dimAddNat(dimAddNat(zero, y), z)) :
    `lhs : dimAddNat(zero, dimAddNat(y, z)) =% dimAddNat(y, z) = dimAddZeroLeft.at(dimAddNat(y, z));
    `rhs : dimAddNat(dimAddNat(zero, y), z) =% dimAddNat(y, z) =
      dimAddZeroLeft.at(y).bothSides({ Nat`u =>> Nat : dimAddNat(u, z) });
    lhs.trans(rhs.sym)
  };

  `step = toForAll% { Nat`k =>> (P(k) Implies% P(succ k)) :
    toImplies% { P(k)`ih =>> P(succ k) :
      toForAll% { Nat`y * Nat`z =>> (dimAddNat(succ k, dimAddNat(y, z)) =% dimAddNat(dimAddNat(succ k, y), z)) :
        `s1 : dimAddNat(succ k, dimAddNat(y, z)) =% succ(dimAddNat(k, dimAddNat(y, z))) =
          dimAddSuccLeft.at(k, dimAddNat(y, z));
        `s2 : succ(dimAddNat(k, dimAddNat(y, z))) =% succ(dimAddNat(dimAddNat(k, y), z)) =
          ih.at(y, z).bothSides(succ);
        `s3 : succ(dimAddNat(dimAddNat(k, y), z)) =% dimAddNat(succ(dimAddNat(k, y)), z) =
          dimAddSuccLeft.at(dimAddNat(k, y), z).sym;
        `s4 : dimAddNat(succ(dimAddNat(k, y)), z) =% dimAddNat(dimAddNat(succ k, y), z) =
          dimAddSuccLeft.at(k, y).sym.bothSides({ Nat`u =>> Nat : dimAddNat(u, z) });
        s1.trans(s2).trans(s3).trans(s4)
      }
    }
  };

  `ind = Nat.induct.at(P).given(base and% step);
  toForAll% { Nat`x * Nat`y * Nat`z =>> (dimAddNat(x, dimAddNat(y, z)) =% dimAddNat(dimAddNat(x, y), z)) :
    ind.at(x).at(y, z)
  }
);

unit

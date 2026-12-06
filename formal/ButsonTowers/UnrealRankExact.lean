import ButsonTowers.UnrealRankSource
import ButsonTowers.UnrealRankFrameFactor
import ButsonTowers.UnrealRankNormalForm

namespace ButsonTowers.UnrealRank

/-- Exact ternary rank of the order-885924 integral matrix from the
archived order-13 seed, three tripling steps and the T631 frame. -/
theorem saved_rank_exact : (savedRepresentative.map (Int.cast : ℤ → F)).rank=246090 := by
  have half : 2*frameNilpotent.rank=Fintype.card FrameIndex := by
    simp [frameNilpotent_rank,FrameIndex,Fintype.card_prod,ZMod.card]
  rw [saved_source_form,rank_frame_factor,rank_dual_block _ _ _ frameNilpotent_square half,
    source_dual_rank,frameNilpotent_rank]

end ButsonTowers.UnrealRank

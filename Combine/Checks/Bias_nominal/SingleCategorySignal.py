"""Use one signal strength in a selected ggH category."""
import re
from HiggsAnalysis.CombinedLimit.PhysicsModel import HiggsMassRangeModel


class SingleCategorySignal(HiggsMassRangeModel):
    def getPOIList(self):
        super().getPOIList()
        self.modelBuilder.doVar("r[1,-20,20]")
        self.modelBuilder.doVar("targetCat[1,1,6]")
        self.modelBuilder.out.var("targetCat").setConstant(True)
        for i in range(1,7):
            self.modelBuilder.factory_(
                f'expr::r_ggHcat{i}("(@0=={i})*@1",targetCat,r)')
        return ["r"]

    def getYieldScale(self, bin, process):
        if not self.DC.isSignal[process]:
            return 1
        if not re.fullmatch(r"ggHcat[1-6]", bin):
            raise ValueError(f"Unexpected signal channel {bin}/{process}")
        return f"r_{bin}"


singleCategorySignal = SingleCategorySignal()

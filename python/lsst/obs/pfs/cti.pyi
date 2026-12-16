import numpy as np

class TrapModel:
    def __init__(
        self,
        density: np.ndarray,
        tau: np.ndarray,
        beta: np.ndarray,
        threshold: float = 0.0,
        chargeScale: float = 1000.0,
        numExpress: int = 5,
    ) -> None: ...
    @property
    def numSpecies(self) -> int: ...
    @property
    def density(self) -> np.ndarray: ...
    @property
    def tau(self) -> np.ndarray: ...
    @property
    def beta(self) -> np.ndarray: ...
    @property
    def threshold(self) -> float: ...
    @property
    def chargeScale(self) -> float: ...
    @property
    def numExpress(self) -> int: ...
    def simulate(
        self,
        image: np.ndarray,
        transfers: np.ndarray,
        reverse: bool = False,
        maxTransfers: float = np.nan,
    ) -> None: ...
    def correct(
        self,
        image: np.ndarray,
        transfers: np.ndarray,
        reverse: bool = False,
        iterations: int = 3,
        maxTransfers: float = np.nan,
    ) -> None: ...

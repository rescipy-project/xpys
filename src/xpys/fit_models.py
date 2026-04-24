from lmfit import Parameters
from lmfitxps import models

class Model():

    def __init__(self, model, params):
        self.model = model
        self.params = params

    def __add__(self, other):
        if isinstance(other, Model):
            return Model(model=self.model + other.model, params=self.params + other.params)
        return NotImplemented

    def __radd__(self, other):
        return self.__add__(other)

class Singlett(Model):

    def __init__(self, amplitude=1000, sigma=0.4, gamma=0.04, gaussian_sigma=0.1, center=84.5):

        self.model = models.ConvGaussianDoniachSinglett(prefix='singlett_', independent_vars=["x"])
        self.params = Parameters()
        self.params.add('singlett_amplitude', value=amplitude)
        self.params.add('singlett_sigma', value=sigma)
        self.params.add('singlett_gamma', value=gamma)
        self.params.add('singlett_gaussian_sigma', value=gaussian_sigma)
        self.params.add('singlett_center', value=center)

class Dublett(Model):

    def __init__(self, amplitude=1000, sigma=0.4, gamma=0.04, gaussian_sigma=0.1, center=84.5, soc=3.6, height_ratio=0.7, fct_coster_kronig=1.04):

        self.model = models.ConvGaussianDoniachDublett(prefix='dublett_', independent_vars=["x"])
        self.params = Parameters()
        self.params.add('dublett_amplitude', value=amplitude)
        self.params.add('dublett_sigma', value=sigma)
        self.params.add('dublett_gamma', value=gamma, min=0)
        self.params.add('dublett_gaussian_sigma', value=gaussian_sigma)
        self.params.add('dublett_center', value=center)
        self.params.add('dublett_soc', value=soc)
        self.params.add('dublett_height_ratio', value=height_ratio)
        self.params.add('dublett_fct_coster_kronig', value=fct_coster_kronig)

class Shirley(Model):

    def __init__(self, k=0.002, const=100):

        self.model = models.ShirleyBG(prefix='shirley_', independent_vars=["y"])
        self.params = Parameters()
        self.params.add('shirley_k', value=k)
        self.params.add('shirley_const', value=const)

class Tougaard(Model):

    def __init__(self, B=148.969, C=144.506, D=268.598, C_d=0.281, extend=30):

        self.model = models.TougaardBG(prefix='tougaard_', independent_vars=["x","y"])
        self.params = Parameters()
        self.params.add('tougaard_B', value=B)
        self.params.add('tougaard_C', value=C)
        self.params.add('tougaard_D', value=D)
        self.params.add('tougaard_C_d', value=C_d)
        self.params.add('tougaard_extend', value=extend)

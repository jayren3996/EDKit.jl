#---------------------------------------------------------------------------------------------------
# Define Pauli basis
#---------------------------------------------------------------------------------------------------
ITensors.space(::SiteType"Pauli") = 4

SiteTypes.state(::StateName"I", ::SiteType"Pauli") = [1, 0, 0, 0]
SiteTypes.state(::StateName"X", ::SiteType"Pauli") = [0, 1, 0, 0]
SiteTypes.state(::StateName"Y", ::SiteType"Pauli") = [0, 0, 1, 0]
SiteTypes.state(::StateName"Z", ::SiteType"Pauli") = [0, 0, 0, 1]
SiteTypes.state(::StateName"Up", ::SiteType"Pauli") = [1/2, 0, 0, 1/2]
SiteTypes.state(::StateName"Dn", ::SiteType"Pauli") = [1/2, 0, 0, -1/2]

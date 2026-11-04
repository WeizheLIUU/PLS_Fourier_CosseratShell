/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture, version 1.0 beta 4      *
 *                (c) 2006-2009 MGH, INRIA, USTL, UJF, CNRS                    *
 *                                                                             *
 * This program is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU General Public License as published by the Free  *
 * Software Foundation; either version 2 of the License, or (at your option)   *
 * any later version.                                                          *
 *                                                                             *
 * This program is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for    *
 * more details.                                                               *
 *                                                                             *
 * You should have received a copy of the GNU General Public License along     *
 * with this program; if not, write to the Free Software Foundation, Inc., 51  *
 * Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.                   *
 *******************************************************************************
 *                            SOFA :: Applications                             *
 *                                                                             *
 * Authors: M. Adam, J. Allard, B. Andre, P-J. Bensoussan, S. Cotin, C. Duriez,*
 * H. Delingette, F. Falipou, F. Faure, S. Fonteneau, L. Heigeas, C. Mendoza,  *
 * M. Nesme, P. Neumann, J-P. de la Plata Alcade, F. Poyer and F. Roy          *
 *                                                                             *
 * Contact information: contact@sofa-framework.org                             *
 ******************************************************************************/
#include <CosseratShell/config.h>

#include <sofa/core/ObjectFactory.h>
#include <sofa/helper/system/PluginManager.h>
using sofa::helper::system::PluginManager;

#include <string>

namespace CosseratShell {
    extern void registerCompatibleShellMatrixProjection(sofa::core::ObjectFactory*);
	extern void registerCosseratMatrixLinearSystem(sofa::core::ObjectFactory*);


    extern void registerCableConstraintIntegration(sofa::core::ObjectFactory *factory);
    extern void registerShellCentroidBodyMapping(sofa::core::ObjectFactory*);
    extern void registerCompatibleShellMapping(sofa::core::ObjectFactory *factory);
    extern void registerCompatibleShellFluidForceField(sofa::core::ObjectFactory *factory);
    extern void registerCompatibleShellMassProperties(sofa::core::ObjectFactory *factory);
    extern void registerCompatibleShell(sofa::core::ObjectFactory *factory);
	extern void registerSurfaceForceArrowVisualModel(sofa::core::ObjectFactory *factory);
	extern void registerCosseratBlockCholeskySolver(sofa::core::ObjectFactory *factory);


	extern "C" {
	SOFA_COSSERATSHELL_API void initExternalModule();
	SOFA_COSSERATSHELL_API const char *getModuleLicense();
	SOFA_COSSERATSHELL_API const char *getModuleName();
	SOFA_COSSERATSHELL_API const char *getModuleVersion();
	SOFA_COSSERATSHELL_API const char *getModuleDescription();
	SOFA_COSSERATSHELL_API const char *getModuleComponentList();
	SOFA_COSSERATSHELL_API void registerObjects(sofa::core::ObjectFactory *factory);
	}

	// Here are just several convenient functions to help user to know what contains
	// the plugin

	void initExternalModule() {
		static bool first = true;
		if (first) {
			sofa::helper::system::PluginManager::getInstance().registerPlugin(MODULE_NAME);
			first = false;
		}


	}

	void registerObjects(sofa::core::ObjectFactory *factory) {
        registerCosseratMatrixLinearSystem(factory);



        registerCompatibleShell(factory);
        registerCompatibleShellMapping(factory);
        registerShellCentroidBodyMapping(factory);
        registerCableConstraintIntegration(factory);
        registerCompatibleShellFluidForceField(factory);
        registerCompatibleShellMassProperties(factory);
        registerCompatibleShellMatrixProjection(factory);
		registerSurfaceForceArrowVisualModel(factory);
		registerCosseratBlockCholeskySolver(factory);
	}

	const char *getModuleLicense() { return "LGPL"; }

	const char *getModuleName() { return CosseratShell::MODULE_NAME; }

	const char *getModuleVersion() { return CosseratShell::MODULE_VERSION; }

	const char *getModuleDescription() { return "Cosserat shells with compatible strain parametrization, native dynamics and cable interaction"; }

	const char *getModuleComponentList() {
		// string containing the names of the classes provided by the plugin
		static std::string classes =
				sofa::core::ObjectFactory::getInstance()->listClassesFromTarget(sofa_tostring(SOFA_TARGET));
		return classes.c_str();
	}

} // namespace CosseratShell

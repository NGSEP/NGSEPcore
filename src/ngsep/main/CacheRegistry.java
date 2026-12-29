/*******************************************************************************
 * NGSEP - Next Generation Sequencing Experience Platform
 * Copyright 2016 Jorge Duitama
 *
 * This file is part of NGSEP.
 *
 *     NGSEP is free software: you can redistribute it and/or modify
 *     it under the terms of the GNU General Public License as published by
 *     the Free Software Foundation, either version 3 of the License, or
 *     (at your option) any later version.
 *
 *     NGSEP is distributed in the hope that it will be useful,
 *     but WITHOUT ANY WARRANTY; without even the implied warranty of
 *     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *     GNU General Public License for more details.
 *
 *     You should have received a copy of the GNU General Public License
 *     along with NGSEP.  If not, see <http://www.gnu.org/licenses/>.
 *******************************************************************************/
package ngsep.main;

import ngsep.discovery.CountsHelper;

/**
 * @author Jorge Duitama
 */
public class CacheRegistry {
	private static Runtime runtime = Runtime.getRuntime();
	public static void initializeCacheResources() {
		CountsHelper helper= new CountsHelper();
		helper.getAllelesList();
		System.err.println("Initialized cache. Memory "+usedMemory());
	}
	
	public static long usedMemory() {
		return (runtime.totalMemory()-runtime.freeMemory())/1000000;
	}
}

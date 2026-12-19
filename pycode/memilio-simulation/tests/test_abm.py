#############################################################################
# Copyright (C) 2020-2026 MEmilio
#
# Authors: Daniel Abele, Khoa Nguyen
#
# Contact: Martin J. Kuehn <Martin.Kuehn@DLR.de>
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#############################################################################

import unittest

import numpy as np
import pickle

import memilio.simulation as mio
import memilio.simulation.abm as abm

global num_age_groups
num_age_groups = 6


class TestAbm(unittest.TestCase):
    """ """

    def test_model(self):
        """ """
        t0 = abm.TimePoint(0)
        sim = abm.Simulation(t0, num_age_groups)
        model = sim.model
        self.assertEqual(len(model.persons), 0)
        self.assertEqual(len(model.locations), 1)

    def test_locations(self):
        """ """
        t0 = abm.TimePoint(0)
        sim = abm.Simulation(t0, num_age_groups)
        model = sim.model

        home_id = model.add_location(abm.LocationType.Home)
        self.assertEqual(len(model.locations), 2)

        home = model.locations[home_id.index()]

        home.infection_parameters.MaximumContacts = 10
        self.assertEqual(home.infection_parameters.MaximumContacts, 10)

    def test_persons(self):
        """ """
        t0 = abm.TimePoint(0)
        sim = abm.Simulation(t0, 6)
        model = sim.model

        home_id = model.add_location(abm.LocationType.Home)
        social_event_id = model.add_location(abm.LocationType.Recreation)

        p1_id = model.add_person(
            home_id, mio.AgeGroup(2), abm.ActivityType.Home)
        p2_id = model.add_person(social_event_id, mio.AgeGroup(
            5), abm.ActivityType.Recreation)

        p1 = model.persons[p1_id.index()]
        p2 = model.persons[p2_id.index()]

        # check persons
        self.assertEqual(len(model.persons), 2)
        self.assertEqual(p1.age, mio.AgeGroup(2))
        self.assertEqual(p1.location.index(), 1)
        self.assertEqual(model.persons[0], p1)
        self.assertEqual(model.persons[1], p2)

    def test_simulation(self):
        """ """
        t0 = abm.TimePoint(0)
        sim = abm.Simulation(t0, num_age_groups)
        model = sim.model

        # add some locations and persons
        home_id = model.add_location(abm.LocationType.Home)
        social_event_id = model.add_location(abm.LocationType.Recreation)
        work_id = model.add_location(abm.LocationType.Work)
        p1_id = model.add_person(
            home_id, mio.AgeGroup(0), abm.ActivityType.Home)
        p2_id = model.add_person(
            home_id, mio.AgeGroup(2), abm.ActivityType.Home)

        for loc in [(home_id, abm.ActivityType.Home), (social_event_id, abm.ActivityType.Recreation), (work_id, abm.ActivityType.Work)]:
            model.assign_location(p1_id, loc[0], loc[1])
            model.assign_location(p2_id, loc[0], loc[1])

        # trips
        trip_list = abm.TripList()
        trip_list.add_trips(
            [abm.Trip(abm.PersonId(0), abm.TimePoint(0) + abm.hours(8), social_event_id, abm.ActivityType.Recreation), abm.Trip(abm.PersonId(1), abm.TimePoint(0) + abm.hours(8), work_id, abm.ActivityType.Work)])

        model.trip_list = trip_list
        model.use_mobility_rules = False
        self.assertEqual(model.trip_list.num_trips(), 2)

        # vaccination
        vaccine = abm.ProtectionEvent(
            abm.ProtectionType.GenericVaccine, abm.TimePoint(0))
        self.assertEqual(vaccine.type,
                         abm.ProtectionType.GenericVaccine)

        # run
        t1 = t0 + abm.days(1)
        sim.advance(t1)

    def test_pickle(self):
        """ verify that pickling the model is possible. does not guarantee correctness of pickling """
        model = abm.Model(num_age_groups)
        model.add_location(abm.LocationType.Home)

        data = pickle.dumps(model)
        pickle_test = pickle.loads(data)

        self.assertEqual(len(pickle_test.locations), 2)  # cemetary + new loc

    def test_history(self):
        """ """
        t0 = abm.TimePoint(0)
        sim = abm.Simulation(t0, num_age_groups)
        model = sim.model

        # add some locations and persons
        home_id = model.add_location(abm.LocationType.Home)
        social_event_id = model.add_location(abm.LocationType.Recreation)
        work_id = model.add_location(abm.LocationType.Work)
        p1_id = model.add_person(
            home_id, mio.AgeGroup(0), abm.ActivityType.Home)
        p2_id = model.add_person(
            home_id, mio.AgeGroup(2), abm.ActivityType.Home)

        for loc in [(home_id, abm.ActivityType.Home), (social_event_id, abm.ActivityType.Recreation), (work_id, abm.ActivityType.Work)]:
            model.assign_location(p1_id, loc[0], loc[1])
            model.assign_location(p2_id, loc[0], loc[1])

        # trips
        trip_list = abm.TripList()
        trip_list.add_trips(
            [abm.Trip(abm.PersonId(0), abm.TimePoint(0) + abm.hours(8), social_event_id, abm.ActivityType.Recreation), abm.Trip(abm.PersonId(1), abm.TimePoint(0) + abm.hours(8), work_id, abm.ActivityType.Work)])

        model.trip_list = trip_list
        model.use_mobility_rules = False
        self.assertEqual(model.trip_list.num_trips(), 2)

        # history
        history = abm.TimeSeriesWriterLogInfectionStateHistory(
            mio.TimeSeries(len(abm.InfectionState.values())))

        # run
        t1 = t0 + abm.hours(50)
        sim.advance(t1, history)
        log = history.get_log()[0]

        self.assertEqual(log.get_num_time_points(), 51)


if __name__ == '__main__':
    unittest.main()
